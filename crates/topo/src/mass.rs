//! Mass properties by boundary integration over each face.
//!
//! The divergence theorem turns volume, area and the first moment of a solid
//! into boundary integrals over its faces:
//!
//! ```text
//! V = (1/3) ∮ p · n dA
//! A = ∮ dA
//! ∫ p dV = (1/4) ∮ p (p · n) dA
//! ```
//!
//! Each face integral is reduced again, this time in parameter space: for a
//! face with parameterisation `r(u, v)` and region `D`,
//!
//! ```text
//! ∬_D g(u, v) du dv = ∮_∂D H(u, v) dv,   H(u, v) = ∫ g(s, v) ds
//! ```
//!
//! by Green's theorem. The boundary is the loop's exact analytic curves
//! (lines, circles, ellipses), integrated with composite Gauss quadrature, and
//! `H` is a nested Gauss integral. Nothing is polygonised, so a circular trim
//! is integrated exactly to quadrature precision rather than to chord error.
//! This is the analytic path ADR-0010 and ADR-0020 require.

use std::fmt;

use plumb_geom::{Curve, Surface};
use plumb_math::{Vec2, Vec3};

use crate::brep::{Brep, CoedgeId, FaceId, LoopId, VertexId};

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
    /// A face has no loops.
    DegenerateLoop { face: FaceId },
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

/// Composite 8-point Gauss quadrature over `[from, to]` (generic form,
/// used by the canonical-domain integrals; per-sample loops use the fused
/// `integrate_h` below). Panel width is capped at an eighth of a period.
fn integrate<T>(from: f64, to: f64, mut integrand: impl FnMut(f64) -> T) -> T
where
    T: Default + Copy + std::ops::Add<T, Output = T> + std::ops::Mul<f64, Output = T>,
{
    if from == to || !(from.is_finite() && to.is_finite()) {
        return T::default();
    }
    const MAX_PANEL: f64 = std::f64::consts::FRAC_PI_4;
    let panels = (((to - from).abs() / MAX_PANEL).ceil() as usize).clamp(8, 256);
    let panel = (to - from) / panels as f64;
    let mut sum = T::default();
    for index in 0..panels {
        let start = from + panel * index as f64;
        for &(node, weight) in &GAUSS {
            sum = sum + integrand(start + panel * node) * (weight * panel);
        }
    }
    sum
}

/// The three `H` integrals of one boundary sample, evaluated together.
///
/// Composite 8-point Gauss quadrature over `[from, to]` at constant `v`
/// (eight panels make a full trigonometric period exact to machine
/// precision, which is what circular trims need; longer spans subdivide so
/// panel width stays at most an eighth of a period, π/4). Returns
/// `(∭ volume integrand, ∭ area integrand, ∭ moment integrand)`, i.e.
/// `∫ sign·p·(rᵤ×rᵥ) ds`, `∫ |rᵤ×rᵥ| ds` and `∫ p·(sign·p·(rᵤ×rᵥ)) ds`
/// with `p = r(s, v) − origin`.
///
/// The three integrals share the same panels, nodes and accumulation order
/// they would have if evaluated separately, and each node's surface point
/// and derivatives are computed once and reused, so fusing them is exact:
/// every accumulator performs precisely the same floating-point operations
/// in the same order as the separate quadrature loops did.
fn integrate_h<S: Surface + ?Sized>(
    surface: &S,
    sign: f64,
    origin: Vec3,
    from: f64,
    to: f64,
    v: f64,
) -> (f64, f64, Vec3) {
    if from == to || !(from.is_finite() && to.is_finite()) {
        return (0.0, 0.0, Vec3::ZERO);
    }
    const MAX_PANEL: f64 = std::f64::consts::FRAC_PI_4;
    let panels = (((to - from).abs() / MAX_PANEL).ceil() as usize).clamp(8, 256);
    let panel = (to - from) / panels as f64;
    let (mut volume, mut area, mut moment) = (0.0_f64, 0.0_f64, Vec3::ZERO);
    for index in 0..panels {
        let start = from + panel * index as f64;
        for &(node, weight) in &GAUSS {
            let uv = Vec2::new(start + panel * node, v);
            let p = surface.eval(uv) - origin;
            let (ru, rv) = surface.d1(uv);
            let cross = ru.cross(rv);
            let signed_dot = sign * p.dot(cross);
            let scaled_weight = weight * panel;
            volume = volume + signed_dot * scaled_weight;
            area = area + cross.length() * scaled_weight;
            moment = moment + (p * signed_dot) * scaled_weight;
        }
    }
    (volume, area, moment)
}

/// `(du/dt, dv/dt)` of a point moving along `tangent` on the surface.
fn param_derivative<S: Surface + ?Sized>(surface: &S, uv: Vec2, tangent: Vec3) -> Vec2 {
    let (ru, rv) = surface.d1(uv);
    let g11 = ru.dot(ru);
    let g12 = ru.dot(rv);
    let g22 = rv.dot(rv);
    let determinant = g11 * g22 - g12 * g12;
    if determinant == 0.0 {
        return Vec2::ZERO;
    }
    let b1 = tangent.dot(ru);
    let b2 = tangent.dot(rv);
    Vec2::new(
        (g22 * b1 - g12 * b2) / determinant,
        (g11 * b2 - g12 * b1) / determinant,
    )
}

struct BoundarySample {
    uv: Vec2,
    dv_dt: f64,
    weight: f64,
}

/// Connected components of faces (sharing an edge), with a reference point
/// per component: the centre of its vertices' bounding box.
///
/// Volume is integrated about each component's own reference point. For an
/// exact closed shell the result is origin-independent, but an arrangement
/// result's faces meet along chords of the true intersection curves, so the
/// patches do not quite close: the volume error then carries a term
/// proportional to the reference point's distance from the shell (a chord
/// area deficit on a far-away cap is amplified by that distance, which is
/// ruinous for a thin slice far from the global origin). Integrating about
/// the shell's own centre removes the amplification.
fn shell_origins(brep: &Brep) -> (Vec<usize>, Vec<Vec3>) {
    let face_count = brep.faces.len();
    let mut parent: Vec<usize> = (0..face_count).collect();
    fn find(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut edge_owner: Vec<Option<usize>> = vec![None; brep.edges.len()];
    let mut bounds: Vec<(Vec3, Vec3)> =
        vec![(Vec3::splat(f64::INFINITY), Vec3::splat(f64::NEG_INFINITY)); face_count];
    for (face_index, face) in brep.faces.iter().enumerate() {
        for &loop_id in &face.loops {
            let Some(loop_) = brep.loop_(loop_id) else {
                continue;
            };
            for &coedge_id in &loop_.coedges {
                let Some(coedge) = brep.coedge(coedge_id) else {
                    continue;
                };
                let edge_index = coedge.edge.index();
                if let Some(edge) = brep.edge(coedge.edge) {
                    for &vertex in &[edge.v0, edge.v1] {
                        if let Some(point) = brep.vertex(vertex).map(|v| v.point) {
                            let (lo, hi) = &mut bounds[face_index];
                            *lo = lo.min(point);
                            *hi = hi.max(point);
                        }
                    }
                }
                match edge_owner.get_mut(edge_index) {
                    Some(slot @ None) => *slot = Some(face_index),
                    Some(Some(other)) => {
                        let (a, b) = (find(&mut parent, face_index), find(&mut parent, *other));
                        if a != b {
                            parent[a] = b;
                        }
                    }
                    None => {}
                }
            }
        }
    }
    // Compact component ids and per-component bounding-box centres.
    let mut comp_id: Vec<usize> = vec![usize::MAX; face_count];
    let mut comp_bounds: Vec<(Vec3, Vec3)> = Vec::new();
    let mut roots: Vec<usize> = Vec::new();
    for face_index in 0..face_count {
        let root = find(&mut parent, face_index);
        let slot = match roots.iter().position(|&r| r == root) {
            Some(slot) => slot,
            None => {
                roots.push(root);
                comp_bounds.push((Vec3::splat(f64::INFINITY), Vec3::splat(f64::NEG_INFINITY)));
                roots.len() - 1
            }
        };
        comp_id[face_index] = slot;
        let (lo, hi) = bounds[face_index];
        let (clo, chi) = &mut comp_bounds[slot];
        *clo = clo.min(lo);
        *chi = chi.max(hi);
    }
    let origins: Vec<Vec3> = comp_bounds
        .iter()
        .map(|&(lo, hi)| {
            if lo.x.is_finite() {
                (lo + hi) * 0.5
            } else {
                Vec3::ZERO
            }
        })
        .collect();
    (comp_id, origins)
}

/// Mass properties of a closed, outward-oriented solid.
///
/// # Errors
///
/// Returns [`MassError`] for dangling references or open loops. Faces with
/// holes are integrated loop by loop, holes subtracting.
pub fn mass_properties(brep: &Brep) -> Result<MassProperties, MassError> {
    let (face_comp, comp_origins) = shell_origins(brep);
    let mut comp_volume = vec![0.0; comp_origins.len()];
    let mut comp_moment = vec![Vec3::ZERO; comp_origins.len()];
    let mut area = 0.0;

    for (face_index, face) in brep.faces.iter().enumerate() {
        if face.loops.is_empty() {
            return Err(MassError::DegenerateLoop {
                face: FaceId(face_index as u32),
            });
        }
        let surface = brep
            .surface(face.surface)
            .ok_or(MassError::DanglingReference)?;
        let sign = if face.same_sense { 1.0 } else { -1.0 };
        // Outer loop first, then holes: each loop is normalized to
        // counter-clockwise in parameter space and holes subtract.
        for (loop_index, &loop_id) in face.loops.iter().enumerate() {
            let face_loop_sign = if loop_index == 0 { 1.0 } else { -1.0 };
            let ordered = ordered_coedges(brep, loop_id)?;
            // A slit loop (outer walk + slit + hole walk in one loop, the
            // shape OCCT writes for a holed cylindrical face) is split at
            // its repeated junction vertex into two subloops, each sampled
            // and integrated fresh; see `slit_split`.
            let subloops = slit_split(brep, loop_id, &ordered, surface)
                .unwrap_or_else(|| vec![(ordered, 1.0)]);
            for (arc_coedges, arc_sign) in &subloops {
                let loop_sign = face_loop_sign * arc_sign;
                let (samples, corner) = boundary_samples(brep, arc_coedges, surface, loop_id)?;
                let samples = with_pole_detour(samples, surface, corner);
                // The boundary integral is orientation-sensitive while the region is
                // not: normalize the loop to counter-clockwise in parameter space.
                let signed_area = loop_signed_area(&samples);
                let orientation = if signed_area < 0.0 { -1.0 } else { 1.0 };
                // Expected traversal orientation in parameter space: an outer
                // loop runs counter-clockwise seen from the face normal, so it
                // is counter-clockwise in (u, v) exactly when the face agrees
                // with the surface sense; a hole runs the other way. When the
                // shoelace sign disagrees, the loop bounds the complementary
                // region of the parameter domain (a sphere or torus segment
                // wrapping the poles/seam, whose (u, v) loop winds around the
                // excluded patch): the boundary integral then evaluates the
                // excluded patch, and the face is the canonical domain minus
                // it. Cylinder/cone regions are contractible in the strip, so
                // a disagreement there cannot be a complement region.
                let expected_orientation = if loop_index == 0 { sign } else { -sign };
                // A loop whose parameter polygon already spans the whole
                // canonical domain (a slit cycle on a closed surface, e.g. the
                // torus primitive) has no complement to take, whatever its
                // traversal convention.
                let canon_uv_area = match surface {
                    crate::geom::SurfaceGeom::Sphere(_) => {
                        std::f64::consts::TAU * std::f64::consts::PI
                    }
                    crate::geom::SurfaceGeom::Torus(_) => {
                        std::f64::consts::TAU * std::f64::consts::TAU
                    }
                    _ => 0.0,
                };
                let complement = signed_area != 0.0
                    && orientation != expected_orientation
                    && signed_area.abs() * 0.5 < canon_uv_area * 0.999
                    && matches!(
                        surface,
                        crate::geom::SurfaceGeom::Sphere(_) | crate::geom::SurfaceGeom::Torus(_)
                    );
                let u0 = samples
                    .iter()
                    .map(|sample| sample.uv.x)
                    .fold(f64::INFINITY, f64::min);
                let mut face_area = 0.0;
                let mut face_volume = 0.0;
                let mut face_moment = Vec3::ZERO;

                for sample in samples {
                    let v = sample.uv.y;
                    let measure = sample.dv_dt * sample.weight;

                    let origin = comp_origins[face_comp[face_index]];
                    let (h_volume, h_area, h_moment) =
                        integrate_h(surface, sign, origin, u0, sample.uv.x, v);
                    face_volume += h_volume * measure / 3.0;
                    face_area += h_area * measure;
                    face_moment += h_moment * (measure * 0.25);
                }
                let comp = face_comp[face_index];
                if complement {
                    // `orientation * face_*` is the excluded patch's integral
                    // (the loop normalized counter-clockwise); the face itself
                    // is the canonical domain minus that patch.
                    let origin = comp_origins[comp];
                    let (canon_volume, canon_moment, canon_area) =
                        canonical_domain_integrals(surface, origin, sign, corner);
                    comp_volume[comp] += loop_sign * (canon_volume - orientation * face_volume);
                    comp_moment[comp] += (canon_moment - face_moment * orientation) * loop_sign;
                    area += loop_sign * (canon_area - face_area.abs());
                } else {
                    comp_volume[comp] += loop_sign * orientation * face_volume;
                    comp_moment[comp] += face_moment * (loop_sign * orientation);
                    // The area is a region property: independent of the loop's orientation.
                    area += loop_sign * face_area.abs();
                }
            }
        }
    }

    // Shift each component's moment back to the global origin:
    // ∫ p dV = ∫ (p - origin) dV + origin * V.
    let mut volume = 0.0;
    let mut moment = Vec3::ZERO;
    for comp in 0..comp_origins.len() {
        volume += comp_volume[comp];
        moment += comp_moment[comp] + comp_origins[comp] * comp_volume[comp];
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

/// Integrals of the volume, moment and area densities over the whole
/// canonical parameter domain of a compact periodic surface (the full
/// sphere or torus), under the same sign and origin conventions as the
/// loop integrals in [`mass_properties`]: returns
/// `(⅓∬ sign·g₀, ¼∬ p·sign·g₀, ∬ |r_u×r_v|)` over the domain, where
/// `g₀ = p·(r_u×r_v)`. The domain is one full period in each periodic
/// parameter starting at the loop corner (the integrands are periodic,
/// so the choice of origin in parameter space does not matter); for a
/// sphere the latitude range is pole to pole.
fn canonical_domain_integrals(
    surface: &crate::geom::SurfaceGeom,
    origin: Vec3,
    sign: f64,
    corner: Vec2,
) -> (f64, Vec3, f64) {
    let (u_lo, u_hi, v_lo, v_hi) = match surface {
        crate::geom::SurfaceGeom::Sphere(_) => (
            corner.x,
            corner.x + std::f64::consts::TAU,
            -std::f64::consts::FRAC_PI_2,
            std::f64::consts::FRAC_PI_2,
        ),
        crate::geom::SurfaceGeom::Torus(_) => (
            corner.x,
            corner.x + std::f64::consts::TAU,
            corner.y,
            corner.y + std::f64::consts::TAU,
        ),
        _ => return (0.0, Vec3::ZERO, 0.0),
    };
    let volume: f64 = integrate(v_lo, v_hi, |v| {
        integrate(u_lo, u_hi, |u| {
            let uv = Vec2::new(u, v);
            let p = surface.eval(uv) - origin;
            let (ru, rv) = surface.d1(uv);
            sign * p.dot(ru.cross(rv))
        })
    }) / 3.0;
    let moment: Vec3 = integrate(v_lo, v_hi, |v| {
        integrate(u_lo, u_hi, |u| {
            let uv = Vec2::new(u, v);
            let p = surface.eval(uv) - origin;
            let (ru, rv) = surface.d1(uv);
            p * (sign * p.dot(ru.cross(rv)))
        })
    }) * 0.25;
    let area: f64 = integrate(v_lo, v_hi, |v| {
        integrate(u_lo, u_hi, |u| {
            let (ru, rv) = surface.d1(Vec2::new(u, v));
            ru.cross(rv).length()
        })
    });
    (volume, moment, area)
}

/// Add the seam detour a pole-containing sphere face needs.
///
/// A face whose loop winds once around the azimuth (net parameter change of
/// one full period) contains a pole in its interior. Its parameter region is
/// then bounded by the loop plus two seam segments at the starting/ending
/// azimuths and the pole latitude segment between them (which contributes
/// nothing, as `dv = 0` there). Appending Gauss samples for the seam segments
/// makes the boundary integral cover the whole region. Which pole is enclosed
/// is decided by the mean latitude of the loop: primitive faces are below a
/// hemisphere, so the enclosed pole is the nearer one.
fn with_pole_detour(
    samples: Vec<BoundarySample>,
    surface: &crate::geom::SurfaceGeom,
    corner: Vec2,
) -> Vec<BoundarySample> {
    if !matches!(surface, crate::geom::SurfaceGeom::Sphere(_)) || samples.len() < 2 {
        return samples;
    }
    let periods = surface.periods();
    let Some(period) = periods.0 else {
        return samples;
    };
    let mut total_dx = 0.0;
    for index in 0..samples.len() {
        let current = samples[index].uv;
        let next = samples[(index + 1) % samples.len()].uv;
        total_dx += plumb_geom::wrap_delta(next - current, periods).x;
    }
    if total_dx.abs() < period * 0.5 {
        return samples;
    }
    let mean_v = samples.iter().map(|sample| sample.uv.y).sum::<f64>() / samples.len() as f64;
    let pole_lat = if mean_v >= 0.0 {
        std::f64::consts::FRAC_PI_2
    } else {
        -std::f64::consts::FRAC_PI_2
    };
    let winding = (total_dx / period).round();
    let u_start = corner.x;
    let u_end = corner.x + winding * period;
    let mut out = samples;
    let seam = |out: &mut Vec<BoundarySample>, u: f64, from: f64, to: f64| {
        const PANELS: usize = 8;
        let span = (to - from) / PANELS as f64;
        for panel in 0..PANELS {
            for &(node, weight) in &GAUSS {
                out.push(BoundarySample {
                    uv: Vec2::new(u, from + span * (panel as f64 + node)),
                    dv_dt: 1.0,
                    weight: weight * span,
                });
            }
        }
    };
    // Up/down the ending azimuth to the pole, across (dv = 0, omitted), then
    // back down/up the starting azimuth to close the loop at the corner.
    seam(&mut out, u_end, corner.y, pole_lat);
    seam(&mut out, u_start, pole_lat, corner.y);
    out
}

/// Coedges of `loop_id` in traversal order, following `next` pointers.
fn ordered_coedges(brep: &Brep, loop_id: LoopId) -> Result<Vec<CoedgeId>, MassError> {
    let loop_ = brep.loop_(loop_id).ok_or(MassError::DanglingReference)?;
    let first = *loop_
        .coedges
        .first()
        .ok_or(MassError::OpenLoop { loop_: loop_id })?;
    let mut ordered = Vec::with_capacity(loop_.coedges.len());
    let mut current = first;
    for _ in 0..loop_.coedges.len() {
        ordered.push(current);
        current = brep
            .coedge(current)
            .ok_or(MassError::DanglingReference)?
            .next;
    }
    if current != first {
        return Err(MassError::OpenLoop { loop_: loop_id });
    }
    Ok(ordered)
}

/// Shoelace sum of a sample polygon (twice its signed (u, v) area, the
/// closing segment from the last sample back to the first included).
fn loop_signed_area(samples: &[BoundarySample]) -> f64 {
    (0..samples.len())
        .map(|i| samples[i].uv.cross(samples[(i + 1) % samples.len()].uv))
        .sum()
}

/// Minimum |shoelace sum| (twice the (u, v) area) a slit subloop must have
/// to be accepted: 1e-12 in uv² units. Genuine subloops over supported
/// geometry (features at least ~1e-3 in xyz) have areas many orders of
/// magnitude larger, while degenerate out-and-back slit walks (a seam
/// excursion to a pole, a full-circle edge alone) sit at rounding level.
const SLIT_MIN_SIGNED_AREA: f64 = 1e-12; // numeric-const: zero-area slit/out-and-back excursion threshold (uv^2)

/// Start vertex of a coedge's traversal, or `None` on a dangling reference.
fn coedge_start(brep: &Brep, coedge_id: CoedgeId) -> Option<VertexId> {
    let coedge = brep.coedge(coedge_id)?;
    let edge = brep.edge(coedge.edge)?;
    Some(if coedge.sense { edge.v0 } else { edge.v1 })
}

/// Split a slit loop at its repeated junction vertex into two subloops.
///
/// Some writers (OCCT, in the C3 corpus) emit a face whose outer boundary
/// and a hole are a *single* loop: the walk goes around the outer
/// boundary, out along a slit to the hole, around the hole, and back
/// along the slit (traversed out and back). The junction vertex where
/// the slit meets the walk therefore appears twice in the loop's vertex
/// sequence. Integrated as one loop in unwrapped (u, v) — where seam
/// copies of the slit sit at different period offsets — the walk reads
/// as outer+hole rather than outer−hole. Splitting at the repeated
/// vertex into the two arcs between its occurrences gives an outer walk
/// and a hole walk; resampled fresh, each integrates as the simple
/// polygon it bounds, the slit segments cancelling within the arcs.
///
/// Returns `(arc coedges, sign)` pairs, the sign being `+1` for the outer
/// walk and `-1` for a hole walk, inferred from orientation: the arc
/// with the larger (u, v) area carries the outer orientation (an outer
/// region always contains its hole), an arc running the other way is a
/// hole. Arcs running the outer's way keep `+1` (a split of the outer
/// walk itself at a seam vertex yields two such arcs). Guards: the
/// repeated vertex must match exactly (same `VertexId`), both arcs need
/// at least two coedges and nonzero (u, v) area, and sphere/torus faces
/// are never split — their loops are handled by the complement-region
/// logic in `mass_properties`, and the torus primitive's full-domain
/// slit cycle must integrate as one loop. `None` falls back to the
/// whole-loop path.
fn slit_split(
    brep: &Brep,
    loop_id: LoopId,
    ordered: &[CoedgeId],
    surface: &crate::geom::SurfaceGeom,
) -> Option<Vec<(Vec<CoedgeId>, f64)>> {
    if matches!(
        surface,
        crate::geom::SurfaceGeom::Sphere(_) | crate::geom::SurfaceGeom::Torus(_)
    ) {
        return None;
    }
    let count = ordered.len();
    if count < 4 {
        return None;
    }
    let mut starts: Vec<VertexId> = Vec::with_capacity(count);
    for &coedge_id in ordered {
        starts.push(coedge_start(brep, coedge_id)?);
    }
    for i in 0..count {
        for j in i + 2..count {
            if starts[j] != starts[i] || count - (j - i) < 2 {
                continue;
            }
            let arc1: Vec<CoedgeId> = ordered[i..j].to_vec();
            let mut arc2: Vec<CoedgeId> = ordered[j..].to_vec();
            arc2.extend_from_slice(&ordered[..i]);
            let Ok((samples1, _)) = boundary_samples(brep, &arc1, surface, loop_id) else {
                continue;
            };
            let Ok((samples2, _)) = boundary_samples(brep, &arc2, surface, loop_id) else {
                continue;
            };
            let area1 = loop_signed_area(&samples1);
            let area2 = loop_signed_area(&samples2);
            if area1.abs() <= SLIT_MIN_SIGNED_AREA || area2.abs() <= SLIT_MIN_SIGNED_AREA {
                continue;
            }
            let orientation = |area: f64| if area < 0.0 { -1.0 } else { 1.0 };
            let outer_orientation = if area1.abs() >= area2.abs() {
                orientation(area1)
            } else {
                orientation(area2)
            };
            let arc_sign = |area: f64| {
                if orientation(area) == outer_orientation {
                    1.0
                } else {
                    -1.0
                }
            };
            return Some(vec![(arc1, arc_sign(area1)), (arc2, arc_sign(area2))]);
        }
    }
    None
}

/// Gauss samples of one loop (or one slit subloop: a closed coedge
/// sequence in traversal order), in parameter space and unwrapped at
/// seams, starting fresh at the sequence's first vertex.
fn boundary_samples(
    brep: &Brep,
    coedges: &[CoedgeId],
    surface: &crate::geom::SurfaceGeom,
    loop_id: LoopId,
) -> Result<(Vec<BoundarySample>, Vec2), MassError> {
    const SEGMENTS: usize = 8;
    if coedges.is_empty() {
        return Err(MassError::OpenLoop { loop_: loop_id });
    }
    let mut samples = Vec::new();
    let mut corner_raw: Option<Vec2> = None;
    let mut previous_raw: Option<Vec2> = None;
    let mut previous_uv: Option<Vec2> = None;
    for &coedge_id in coedges {
        let coedge = brep.coedge(coedge_id).ok_or(MassError::DanglingReference)?;
        let edge = brep.edge(coedge.edge).ok_or(MassError::DanglingReference)?;
        let curve = brep.curve(edge.curve).ok_or(MassError::DanglingReference)?;
        let (t0, t1) = if coedge.sense {
            (edge.t0, edge.t1)
        } else {
            (edge.t1, edge.t0)
        };
        // A straight edge is smooth in the parameter, so one Gauss panel is
        // plenty; analytic curves keep the composite panels that make a
        // trigonometric period exact.
        let segments = match curve {
            crate::geom::CurveGeom::Line(_) => 1,
            _ => SEGMENTS,
        };
        if corner_raw.is_none() {
            let point = curve.eval(t0);
            corner_raw = Some(
                surface
                    .invert(point)
                    .unwrap_or_else(|| surface.closest_point(point).0),
            );
        }
        let span = (t1 - t0) / segments as f64;
        let periods = surface.periods();
        for segment in 0..segments {
            for &(node, weight) in &GAUSS {
                let t = t0 + span * (segment as f64 + node);
                let point = curve.eval(t);
                let raw = surface
                    .invert(point)
                    .unwrap_or_else(|| surface.closest_point(point).0);
                let uv = match (previous_raw, previous_uv) {
                    (Some(raw_previous), Some(uv_previous)) => {
                        uv_previous + plumb_geom::wrap_delta(raw - raw_previous, periods)
                    }
                    _ => raw,
                };
                previous_raw = Some(raw);
                previous_uv = Some(uv);
                let derivative = param_derivative(surface, uv, curve.derivative(t));
                samples.push(BoundarySample {
                    uv,
                    dv_dt: derivative.y,
                    weight: weight * span,
                });
            }
        }
    }
    // The loop's starting corner, period-shifted next to the first sample.
    let first_uv = samples
        .first()
        .map(|sample| sample.uv)
        .unwrap_or(Vec2::ZERO);
    let periods = surface.periods();
    let shift = |value: f64, reference: f64, period: Option<f64>| match period {
        Some(period) => ((reference - value) / period).round() * period,
        None => 0.0,
    };
    let corner_raw = corner_raw.unwrap_or(first_uv);
    let corner = corner_raw
        + Vec2::new(
            shift(corner_raw.x, first_uv.x, periods.0),
            shift(corner_raw.y, first_uv.y, periods.1),
        );
    Ok((samples, corner))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitives::box_brep;
    use plumb_math::TOL_LEN;

    #[test]
    fn box_mass_is_exact() {
        let size = Vec3::new(2.0, 3.0, 4.0);
        let brep = box_brep(size).expect("valid box");
        let mass = mass_properties(&brep).expect("mass");
        assert!((mass.volume - 24.0).abs() / 24.0 < 1e-14, "{}", mass.volume);
        assert!((mass.area - 52.0).abs() / 52.0 < 1e-14, "{}", mass.area);
        assert!(mass.centroid.length() < 1e-14);
    }

    #[test]
    fn circular_trim_is_integrated_exactly() {
        // Two disk faces sharing one circular edge: zero volume, exact disk
        // area. This is the curved-trim case the gate cares about.
        use crate::brep::BrepBuilder;
        use crate::geom::CurveGeom;
        use plumb_geom::{Circle, Plane};

        let radius = 3.0;
        let mut builder = BrepBuilder::new();
        let circle = builder.add_curve(CurveGeom::Circle(
            Circle::new(Vec3::ZERO, Vec3::Z, radius).expect("circle"),
        ));
        let vertex = builder.add_vertex(Vec3::new(radius, 0.0, 0.0), TOL_LEN);
        let edge = builder.add_edge(circle, vertex, vertex, 0.0, std::f64::consts::TAU, TOL_LEN);
        // Outward-facing loops: seen from outside, each is counter-clockwise.
        let bottom_loop = builder.add_loop(&[(edge, false)]);
        let top_loop = builder.add_loop(&[(edge, true)]);
        let bottom_surface = builder.add_surface(crate::geom::SurfaceGeom::Plane(
            Plane::from_normal(Vec3::ZERO, -Vec3::Z).expect("plane"),
        ));
        let top_surface = builder.add_surface(crate::geom::SurfaceGeom::Plane(
            Plane::from_normal(Vec3::ZERO, Vec3::Z).expect("plane"),
        ));
        builder.add_face(bottom_surface, true, &[bottom_loop], TOL_LEN);
        builder.add_face(top_surface, true, &[top_loop], TOL_LEN);
        let brep = builder.finish().expect("lens");

        let mass = mass_properties(&brep).expect("mass");
        let expected = std::f64::consts::PI * radius * radius;
        assert!(
            (mass.area - 2.0 * expected).abs() / (2.0 * expected) < 1e-14,
            "{}",
            mass.area
        );
        assert!(mass.volume.abs() < 1e-12, "{}", mass.volume);
    }

    #[test]
    fn sphere_cap_segment_mass_is_exact() {
        // A spherical cap larger than a hemisphere (plane at x = -2 on an
        // r = 6 sphere), bounded by one full circle that crosses the
        // sphere's u-seam: in (azimuth, latitude) space the loop winds
        // around the excluded small cap, so the face is the complement of
        // the loop's parameter-space interior. Closed by the flat disk.
        use crate::brep::BrepBuilder;
        use crate::geom::CurveGeom;
        use plumb_geom::{Circle, Curve, Plane, Sphere};

        let radius: f64 = 6.0;
        let plane_x: f64 = -2.0;
        let circle_radius = (radius * radius - plane_x * plane_x).sqrt();
        let circle =
            Circle::new(Vec3::new(plane_x, 0.0, 0.0), Vec3::X, circle_radius).expect("circle");
        let mut builder = BrepBuilder::new();
        let curve = builder.add_curve(CurveGeom::Circle(circle));
        let vertex = builder.add_vertex(circle.eval(0.0), TOL_LEN);
        let edge = builder.add_edge(curve, vertex, vertex, 0.0, std::f64::consts::TAU, TOL_LEN);
        let sphere_loop = builder.add_loop(&[(edge, true)]);
        let disk_loop = builder.add_loop(&[(edge, false)]);
        let sphere_surface = builder.add_surface(crate::geom::SurfaceGeom::Sphere(
            Sphere::new(Vec3::ZERO, radius).expect("sphere"),
        ));
        let disk_surface = builder.add_surface(crate::geom::SurfaceGeom::Plane(
            Plane::from_normal(Vec3::new(plane_x, 0.0, 0.0), Vec3::X).expect("plane"),
        ));
        let sphere_face = builder.add_face(sphere_surface, true, &[sphere_loop], TOL_LEN);
        // The disk's outward normal is -X, against the plane's own normal.
        let disk_face = builder.add_face(disk_surface, false, &[disk_loop], TOL_LEN);
        builder.add_shell(&[sphere_face, disk_face], true);
        let brep = builder.finish().expect("cap solid");

        let mass = mass_properties(&brep).expect("mass");
        // Cap height from the +X pole down to the plane.
        let h = radius - plane_x;
        let expected_volume = std::f64::consts::PI * h * h * (radius - h / 3.0);
        let expected_area =
            2.0 * std::f64::consts::PI * radius * h + std::f64::consts::PI * circle_radius.powi(2);
        assert!(
            (mass.volume - expected_volume).abs() / expected_volume < 1e-9,
            "volume {} vs {expected_volume}",
            mass.volume
        );
        assert!(
            (mass.area - expected_area).abs() / expected_area < 1e-9,
            "area {} vs {expected_area}",
            mass.area
        );
        // ∫x dV over the cap = π·256 for these dimensions (see test data).
        assert!(
            (mass.centroid.x - 1.2).abs() < 1e-8,
            "centroid {}",
            mass.centroid.x
        );
        assert!(mass.centroid.y.abs() < 1e-8 && mass.centroid.z.abs() < 1e-8);
    }

    /// Hollow-looking closed solid for the slit-loop tests: a cylinder
    /// (radius 4, height 6) whose lateral face has a rectangular hole in
    /// (u, v) (`u ∈ [0.7, 1.9]`, `z ∈ [1.5, 3.5]`) plugged by a second
    /// cylindrical patch, so the solid is exactly the full cylinder. The
    /// lateral face is a *single* loop: outer rectangle, then a slit up
    /// the `u = 0.7` generator, around the hole, and back down the slit
    /// (the junction vertex at `z = 0` repeats). `rotated` starts that
    /// same loop at the hole corner instead of at the junction.
    /// Returns the B-rep and the lateral face's loop id.
    fn slit_cylinder_brep(rotated: bool) -> (Brep, LoopId) {
        use crate::brep::{BrepBuilder, VertexId};
        use crate::geom::{CurveGeom, SurfaceGeom};
        use plumb_geom::{Circle, Cylinder, Line, Plane};

        let (radius, height) = (4.0_f64, 6.0_f64);
        let (u1, u2, z1, z2) = (0.7_f64, 1.9_f64, 1.5_f64, 3.5_f64);
        let cylinder = Cylinder::new(Vec3::ZERO, Vec3::Z, radius).expect("cylinder");
        let point = |u: f64, z: f64| cylinder.radial(u) * radius + Vec3::new(0.0, 0.0, z);

        let mut builder = BrepBuilder::new();
        let junction = builder.add_vertex(point(u1, 0.0), TOL_LEN);
        let top_junction = builder.add_vertex(point(u1, height), TOL_LEN);
        let mut hole = |u: f64, z: f64| builder.add_vertex(point(u, z), TOL_LEN);
        let (h1, h2, h3, h4): (VertexId, VertexId, VertexId, VertexId) =
            (hole(u1, z1), hole(u2, z1), hole(u2, z2), hole(u1, z2));

        let flat_circle = |builder: &mut BrepBuilder, z: f64| {
            builder.add_curve(CurveGeom::Circle(
                Circle::new(Vec3::new(0.0, 0.0, z), Vec3::Z, radius).expect("circle"),
            ))
        };
        let generator = |builder: &mut BrepBuilder, from: Vec3| {
            builder.add_curve(CurveGeom::Line(Line::new(from, Vec3::Z).expect("line")))
        };
        let bottom_curve = flat_circle(&mut builder, 0.0);
        let top_curve = flat_circle(&mut builder, height);
        let hole_bottom_curve = flat_circle(&mut builder, z1);
        let hole_top_curve = flat_circle(&mut builder, z2);
        let outer_generator = generator(&mut builder, point(u1, 0.0));
        let hole_left = generator(&mut builder, point(u1, z1));
        let hole_right = generator(&mut builder, point(u2, z1));

        let turn = std::f64::consts::TAU;
        let bottom_edge =
            builder.add_edge(bottom_curve, junction, junction, u1, u1 + turn, TOL_LEN);
        let outer_generator_edge = builder.add_edge(
            outer_generator,
            junction,
            top_junction,
            0.0,
            height,
            TOL_LEN,
        );
        let top_edge = builder.add_edge(
            top_curve,
            top_junction,
            top_junction,
            u1,
            u1 + turn,
            TOL_LEN,
        );
        // The slit is the lower part of the junction generator.
        let slit_edge = builder.add_edge(outer_generator, junction, h1, 0.0, z1, TOL_LEN);
        let hole_left_edge = builder.add_edge(hole_left, h1, h4, 0.0, z2 - z1, TOL_LEN);
        let hole_top_edge = builder.add_edge(hole_top_curve, h4, h3, u1, u2, TOL_LEN);
        let hole_right_edge = builder.add_edge(hole_right, h2, h3, 0.0, z2 - z1, TOL_LEN);
        let hole_bottom_edge = builder.add_edge(hole_bottom_curve, h1, h2, u1, u2, TOL_LEN);

        // Outer walk counter-clockwise in (u, v), then the slit out, the
        // hole clockwise, and the slit back: one weakly simple loop.
        let outer = [
            (bottom_edge, true),
            (outer_generator_edge, true),
            (top_edge, false),
            (outer_generator_edge, false),
        ];
        let hole_walk = [
            (slit_edge, true),
            (hole_left_edge, true),
            (hole_top_edge, true),
            (hole_right_edge, false),
            (hole_bottom_edge, false),
            (slit_edge, false),
        ];
        let lateral_uses: Vec<(crate::brep::EdgeId, bool)> = if rotated {
            [
                hole_walk[1],
                hole_walk[2],
                hole_walk[3],
                hole_walk[4],
                hole_walk[5],
                outer[0],
                outer[1],
                outer[2],
                outer[3],
                hole_walk[0],
            ]
            .to_vec()
        } else {
            [outer.as_slice(), hole_walk.as_slice()].concat()
        };
        let lateral_loop = builder.add_loop(&lateral_uses);
        // The plug patch: the same rectangle traversed counter-clockwise.
        let patch_loop = builder.add_loop(&[
            (hole_bottom_edge, true),
            (hole_right_edge, true),
            (hole_top_edge, false),
            (hole_left_edge, false),
        ]);
        let bottom_loop = builder.add_loop(&[(bottom_edge, false)]);
        let top_loop = builder.add_loop(&[(top_edge, true)]);

        let lateral_surface = builder.add_surface(SurfaceGeom::Cylinder(cylinder));
        let bottom_surface = builder.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(Vec3::ZERO, -Vec3::Z).expect("plane"),
        ));
        let top_surface = builder.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(Vec3::new(0.0, 0.0, height), Vec3::Z).expect("plane"),
        ));
        let lateral = builder.add_face(lateral_surface, true, &[lateral_loop], TOL_LEN);
        let patch = builder.add_face(lateral_surface, true, &[patch_loop], TOL_LEN);
        let bottom = builder.add_face(bottom_surface, true, &[bottom_loop], TOL_LEN);
        let top = builder.add_face(top_surface, true, &[top_loop], TOL_LEN);
        builder.add_shell(&[lateral, patch, bottom, top], true);
        (builder.finish().expect("slit cylinder"), lateral_loop)
    }

    #[test]
    fn slit_loop_cylindrical_face_mass_is_exact() {
        // The hole in the lateral face is plugged by a co-surface patch,
        // so the solid is the full cylinder: volume πr²h, area 2πrh + 2πr².
        // Reading the slit loop as outer+hole instead of outer−hole
        // (plus the plug) misses the volume by twice the hole patch's
        // contribution, about 4% here.
        let (brep, lateral_loop) = slit_cylinder_brep(false);
        // The split path must actually engage on this loop (junction
        // vertex repeated at positions 0 and 4), outer arc first.
        let face = brep
            .faces
            .iter()
            .find(|face| face.loops.contains(&lateral_loop))
            .expect("lateral face");
        let surface = brep.surface(face.surface).expect("surface");
        let ordered = ordered_coedges(&brep, lateral_loop).expect("ordered");
        let split = slit_split(&brep, lateral_loop, &ordered, surface).expect("slit split");
        assert_eq!(split.len(), 2);
        assert_eq!(split[0].0.len(), 4, "outer walk");
        assert_eq!(split[0].1, 1.0, "outer walk adds");
        assert_eq!(split[1].0.len(), 6, "slit + hole walk");
        assert_eq!(split[1].1, -1.0, "hole walk subtracts");

        let mass = mass_properties(&brep).expect("mass");
        let (radius, height) = (4.0_f64, 6.0_f64);
        let expected_volume = std::f64::consts::PI * radius * radius * height;
        let expected_area = 2.0 * std::f64::consts::PI * radius * height
            + 2.0 * std::f64::consts::PI * radius * radius;
        assert!(
            (mass.volume - expected_volume).abs() / expected_volume < 1e-6,
            "volume {} vs {expected_volume}",
            mass.volume
        );
        assert!(
            (mass.area - expected_area).abs() / expected_area < 1e-6,
            "area {} vs {expected_area}",
            mass.area
        );
        assert!(
            mass.centroid.x.abs() < 1e-6
                && mass.centroid.y.abs() < 1e-6
                && (mass.centroid.z - height / 2.0).abs() < 1e-6,
            "centroid {:?}",
            mass.centroid
        );
    }

    #[test]
    fn slit_split_handles_occt_like_sequence_from_any_start() {
        // Same slit loop as `slit_cylinder_brep`, but rotated so it starts
        // at the hole corner `h1` (sequence: hole walk, slit back, outer
        // walk, slit out). The repeated vertex is `h1` (positions 0 and
        // 4); the split must yield the pure hole rectangle (4 coedges,
        // hole sign) and the outer walk carrying both slit traversals
        // (6 coedges, outer sign).
        let (brep, lateral_loop) = slit_cylinder_brep(true);
        let face = brep
            .faces
            .iter()
            .find(|face| face.loops.contains(&lateral_loop))
            .expect("lateral face");
        let surface = brep.surface(face.surface).expect("surface");
        let ordered = ordered_coedges(&brep, lateral_loop).expect("ordered");
        assert_eq!(ordered.len(), 10);

        let split = slit_split(&brep, lateral_loop, &ordered, surface).expect("slit split");
        assert_eq!(split.len(), 2);
        let (hole_arc, hole_sign) = &split[0];
        let (outer_arc, outer_sign) = &split[1];
        assert_eq!(hole_arc.len(), 4, "hole rectangle");
        assert_eq!(*hole_sign, -1.0, "hole walk subtracts");
        assert_eq!(outer_arc.len(), 6, "outer walk with both slit traversals");
        assert_eq!(*outer_sign, 1.0, "outer walk adds");

        // Orientation pairing from the walk order: hole runs clockwise
        // in (u, v), outer counter-clockwise, and the outer's signed
        // area dominates (it contains the hole).
        let (hole_samples, _) =
            boundary_samples(&brep, hole_arc, surface, lateral_loop).expect("hole samples");
        let (outer_samples, _) =
            boundary_samples(&brep, outer_arc, surface, lateral_loop).expect("outer samples");
        let hole_area = loop_signed_area(&hole_samples);
        let outer_area = loop_signed_area(&outer_samples);
        assert!(hole_area < 0.0, "hole signed area {hole_area}");
        assert!(outer_area > 0.0, "outer signed area {outer_area}");
        assert!(outer_area.abs() > hole_area.abs());
    }

    /// Spherical cap (latitude `v0 = 0.4` on an `r = 6` sphere) closed by
    /// its disk, optionally with a zero-area meridian slit from the
    /// boundary point at `u = 0` up to the north pole and back inserted
    /// in the spherical loop (the pole vertex repeats). The slit variant
    /// differs from the plain loop only by that out-and-back excursion.
    fn pole_slit_cap_brep(with_slit: bool) -> Brep {
        use crate::brep::BrepBuilder;
        use crate::geom::{CurveGeom, SurfaceGeom};
        use plumb_geom::{Circle, Plane, Sphere};
        let radius = 6.0_f64;
        let v0 = 0.4_f64;
        let h = radius * v0.sin();
        let cr = radius * v0.cos();
        let mut b = BrepBuilder::new();
        let lat_curve = b.add_curve(CurveGeom::Circle(Circle {
            center: Vec3::new(0.0, 0.0, h),
            u_axis: Vec3::X,
            v_axis: Vec3::Y,
            radius: cr,
        }));
        let mer_curve = b.add_curve(CurveGeom::Circle(Circle {
            center: Vec3::ZERO,
            u_axis: Vec3::X,
            v_axis: Vec3::Z,
            radius,
        }));
        let a = b.add_vertex(Vec3::new(cr, 0.0, h), TOL_LEN);
        let n = b.add_vertex(Vec3::new(0.0, 0.0, radius), TOL_LEN);
        let lat = b.add_edge(lat_curve, a, a, 0.0, std::f64::consts::TAU, TOL_LEN);
        let mer = b.add_edge(mer_curve, a, n, v0, std::f64::consts::FRAC_PI_2, TOL_LEN);
        let sphere_loop = if with_slit {
            b.add_loop(&[(lat, true), (mer, true), (mer, false)])
        } else {
            b.add_loop(&[(lat, true)])
        };
        let disk_loop = b.add_loop(&[(lat, false)]);
        let ss = b.add_surface(SurfaceGeom::Sphere(
            Sphere::new(Vec3::ZERO, radius).unwrap(),
        ));
        let ds = b.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(Vec3::new(0.0, 0.0, h), Vec3::Z).unwrap(),
        ));
        let sf = b.add_face(ss, true, &[sphere_loop], TOL_LEN);
        let df = b.add_face(ds, false, &[disk_loop], TOL_LEN);
        b.add_shell(&[sf, df], true);
        b.finish().unwrap()
    }

    /// Spherical segment `x <= 2` of an `r = 6` sphere (the complement
    /// of the small cap around the `+X` equator point, whose bounding
    /// circle crosses the `u = 0` seam at the top/bottom vertices
    /// `(2, 0, ±√32)`), closed by the disk at `x = 2`. With `with_slits`
    /// the loop carries the C3 `cylinder_minus_sphere` shape: at the
    /// lower seam vertex a meridian excursion to the south pole and
    /// back, and at the upper seam vertex the same to the north pole.
    /// In unwrapped `(u, v)` the loop winds around the excluded cap
    /// (complement-region path), and the excursions are zero-area
    /// spikes along `u = 0`.
    fn two_slit_segment_brep(with_slits: bool) -> Brep {
        use crate::brep::BrepBuilder;
        use crate::geom::{CurveGeom, SurfaceGeom};
        use plumb_geom::{Circle, Plane, Sphere};
        let radius = 6.0_f64;
        let d = 2.0_f64;
        let cr = (radius * radius - d * d).sqrt();
        let s0 = (d / radius).acos();
        let upper = Vec3::new(d, 0.0, cr);
        let lower = Vec3::new(d, 0.0, -cr);
        let mut b = BrepBuilder::new();
        let circ = b.add_curve(CurveGeom::Circle(Circle {
            center: Vec3::new(d, 0.0, 0.0),
            u_axis: Vec3::Y,
            v_axis: Vec3::Z,
            radius: cr,
        }));
        let mer = b.add_curve(CurveGeom::Circle(Circle {
            center: Vec3::ZERO,
            u_axis: Vec3::X,
            v_axis: Vec3::Z,
            radius,
        }));
        let vu = b.add_vertex(upper, TOL_LEN);
        let vl = b.add_vertex(lower, TOL_LEN);
        let vn = b.add_vertex(Vec3::new(0.0, 0.0, radius), TOL_LEN);
        let vs = b.add_vertex(Vec3::new(0.0, 0.0, -radius), TOL_LEN);
        let front = b.add_edge(
            circ,
            vl,
            vu,
            -std::f64::consts::FRAC_PI_2,
            std::f64::consts::FRAC_PI_2,
            TOL_LEN,
        );
        let back = b.add_edge(
            circ,
            vu,
            vl,
            std::f64::consts::FRAC_PI_2,
            3.0 * std::f64::consts::FRAC_PI_2,
            TOL_LEN,
        );
        let north = b.add_edge(mer, vu, vn, s0, std::f64::consts::FRAC_PI_2, TOL_LEN);
        let south = b.add_edge(mer, vl, vs, -s0, -std::f64::consts::FRAC_PI_2, TOL_LEN);
        let sphere_loop = if with_slits {
            b.add_loop(&[
                (front, false),
                (south, true),
                (south, false),
                (back, false),
                (north, true),
                (north, false),
            ])
        } else {
            b.add_loop(&[(front, false), (back, false)])
        };
        let disk_loop = b.add_loop(&[(front, true), (back, true)]);
        let ss = b.add_surface(SurfaceGeom::Sphere(
            Sphere::new(Vec3::ZERO, radius).unwrap(),
        ));
        let ds = b.add_surface(SurfaceGeom::Plane(
            Plane::from_normal(Vec3::new(d, 0.0, 0.0), Vec3::X).unwrap(),
        ));
        let sf = b.add_face(ss, true, &[sphere_loop], TOL_LEN);
        let df = b.add_face(ds, true, &[disk_loop], TOL_LEN);
        b.add_shell(&[sf, df], true);
        b.finish().unwrap()
    }

    #[test]
    fn pole_slit_spherical_cap_mass_is_exact() {
        // The out-and-back meridian excursion to the pole must not
        // change the cap's mass: up and back along the same meridian
        // (`u` constant) the boundary integrand cancels, and the pole
        // detour closes the winding loop as before.
        use std::f64::consts::PI;
        let (r, v0) = (6.0_f64, 0.4_f64);
        let h = r * v0.sin();
        let hc = r - h;
        let expected_volume = PI * hc * hc * (r - hc / 3.0);
        let expected_area = 2.0 * PI * r * hc + PI * (r * v0.cos()).powi(2);
        // ∫π(R²z²/2 − z⁴/4) dz over the cap slices gives the first moment.
        let slice_moment = |z: f64| PI * (r * r * z * z / 2.0 - z.powi(4) / 4.0);
        let expected_cz = (slice_moment(r) - slice_moment(h)) / expected_volume;
        for with_slit in [false, true] {
            let brep = pole_slit_cap_brep(with_slit);
            let mass = mass_properties(&brep).expect("mass");
            assert!(
                (mass.volume - expected_volume).abs() / expected_volume < 1e-12,
                "slit={with_slit} volume {} vs {expected_volume}",
                mass.volume
            );
            assert!(
                (mass.area - expected_area).abs() / expected_area < 1e-12,
                "slit={with_slit} area {} vs {expected_area}",
                mass.area
            );
            assert!(
                (mass.centroid.z - expected_cz).abs() / expected_cz < 1e-12,
                "slit={with_slit} centroid z {} vs {expected_cz}",
                mass.centroid.z
            );
            assert!(mass.centroid.x.abs() < 1e-12 && mass.centroid.y.abs() < 1e-12);
        }
    }

    #[test]
    fn pole_slit_spherical_segment_mass_is_exact() {
        // C3 `cylinder_minus_sphere` shape at analytic-circle scale:
        // a spherical segment whose loop winds around the excluded cap
        // in `(u, v)` (complement region) and carries zero-area pole
        // excursions at both seam-crossing vertices. The excursions
        // contribute nothing (same `u`, traversed both ways), so the
        // slit and plain loops must both give the segment mass exact.
        use std::f64::consts::PI;
        let (r, d) = (6.0_f64, 2.0_f64);
        let hc = r - d;
        let cap_volume = PI * hc * hc * (r - hc / 3.0);
        let expected_volume = 4.0 / 3.0 * PI * r.powi(3) - cap_volume;
        let expected_area = 4.0 * PI * r * r - 2.0 * PI * r * hc + PI * (r * r - d * d);
        let slice_moment = |x: f64| PI * (r * r * x * x / 2.0 - x.powi(4) / 4.0);
        let expected_cx = -(slice_moment(r) - slice_moment(d)) / expected_volume;
        for with_slits in [false, true] {
            let brep = two_slit_segment_brep(with_slits);
            let mass = mass_properties(&brep).expect("mass");
            assert!(
                (mass.volume - expected_volume).abs() / expected_volume < 1e-9,
                "slits={with_slits} volume {} vs {expected_volume}",
                mass.volume
            );
            assert!(
                (mass.area - expected_area).abs() / expected_area < 1e-9,
                "slits={with_slits} area {} vs {expected_area}",
                mass.area
            );
            assert!(
                (mass.centroid.x - expected_cx).abs() < 1e-9,
                "slits={with_slits} centroid x {} vs {expected_cx}",
                mass.centroid.x
            );
            assert!(mass.centroid.y.abs() < 1e-9 && mass.centroid.z.abs() < 1e-9);
        }
    }

    #[test]
    fn slit_split_ignores_plain_cylinder_loop() {
        // The cylinder primitive's lateral loop revisits its seam
        // vertices only consecutively (full-circle edges) and must not
        // be split: the whole-loop path integrates it exactly (see the
        // primitive mass tests).
        let brep = crate::primitives::cylinder_brep(2.0, 5.0).expect("cylinder");
        let face = &brep.faces[0];
        let surface = brep.surface(face.surface).expect("surface");
        let loop_id = face.loops[0];
        let ordered = ordered_coedges(&brep, loop_id).expect("ordered");
        assert!(slit_split(&brep, loop_id, &ordered, surface).is_none());
    }
}
