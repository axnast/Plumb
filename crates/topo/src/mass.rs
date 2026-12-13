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
            let loop_sign = if loop_index == 0 { 1.0 } else { -1.0 };
            let (samples, corner) = boundary_samples(brep, loop_id, surface)?;
            let samples = with_pole_detour(samples, surface, corner);
            // The boundary integral is orientation-sensitive while the region is
            // not: normalize the loop to counter-clockwise in parameter space.
            let signed_area: f64 = (0..samples.len())
                .map(|i| samples[i].uv.cross(samples[(i + 1) % samples.len()].uv))
                .sum();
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
                crate::geom::SurfaceGeom::Sphere(_) => std::f64::consts::TAU * std::f64::consts::PI,
                crate::geom::SurfaceGeom::Torus(_) => std::f64::consts::TAU * std::f64::consts::TAU,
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

/// Gauss samples of one loop, in parameter space and unwrapped at seams.
fn boundary_samples(
    brep: &Brep,
    loop_id: LoopId,
    surface: &crate::geom::SurfaceGeom,
) -> Result<(Vec<BoundarySample>, Vec2), MassError> {
    const SEGMENTS: usize = 8;
    let loop_ = brep.loop_(loop_id).ok_or(MassError::DanglingReference)?;
    let mut samples = Vec::new();
    let mut corner_raw: Option<Vec2> = None;
    let mut previous_raw: Option<Vec2> = None;
    let mut previous_uv: Option<Vec2> = None;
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
        coedge_id = coedge.next;
    }
    if coedge_id != loop_.coedges[0] {
        return Err(MassError::OpenLoop { loop_: loop_id });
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
}
