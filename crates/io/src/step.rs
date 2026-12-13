//! STEP AP214 export for the analytic subset of the B-rep.
//!
//! The writer emits a single `MANIFOLD_SOLID_BREP` per shell for closed
//! manifold solids whose faces are planes, circular cylinders, cones,
//! spheres or tori and whose edges are lines, circles or ellipses. Any other surface
//! or curve reachable from a shell is rejected with
//! [`StepError::Unsupported`] before anything is written. See
//! `docs/STEP.md` for the entity mapping and limits.
//!
//! Edge geometry is wrapped in `SURFACE_CURVE`/`SEAM_CURVE` with one
//! `PCURVE` per (edge, face) use — a degree-1 B-spline through uv samples
//! fitted by adaptive bisection (mapped midpoint deviation at most
//! `tol.len / 4`; see `compute_pcurve_samples`). Edges whose pcurve
//! cannot be fitted (no surface inverse, a sample off the face surface,
//! over the sample cap) fall back to the bare master curve.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::io::{self, Write};

use plumb_geom::{Curve as _, Surface as _, wrap_delta};
use plumb_math::{Tol, Vec2, Vec3};
use plumb_topo::{Brep, CurveGeom, SurfaceGeom};

/// Errors produced by the STEP writer.
#[derive(Clone, Debug, PartialEq)]
pub enum StepError {
    /// The B-rep has no shell, so there is no solid to export.
    Empty,
    /// The tolerance's linear component was zero, negative or non-finite.
    InvalidTolerance {
        /// The offending linear tolerance.
        value: f64,
    },
    /// A per-solid colour component was outside `0..=1` or non-finite.
    InvalidColour {
        /// Shell index (in B-rep shell order) the colour belongs to.
        shell: usize,
        /// The offending `(red, green, blue)` components.
        colour: (f64, f64, f64),
    },
    /// The colours slice does not have exactly one entry per shell.
    ColourCountMismatch {
        /// Number of shells in the B-rep.
        expected: usize,
        /// Number of entries in the colours slice.
        actual: usize,
    },
    /// The product-names slice is neither empty nor one entry per shell.
    NameCountMismatch {
        /// Number of shells in the B-rep.
        expected: usize,
        /// Number of entries in the names slice.
        actual: usize,
    },
    /// A reachable entity is outside the supported AP214 subset.
    Unsupported {
        /// The entity, e.g. `surface 0` or `curve 2`.
        entity: String,
    },
    /// An entity's geometry cannot be represented (zero radius, a zero
    /// direction, a zero-length parameter range, non-finite coordinates).
    Degenerate {
        /// The entity, e.g. `surface 1 (Cylinder)`.
        entity: String,
    },
    /// An index references an entity the B-rep does not contain, or a
    /// face/loop/shell is structurally empty.
    Invalid {
        /// Kind of entity, e.g. `face`.
        entity: &'static str,
        /// Arena index of the offending entity.
        index: usize,
        /// What is wrong with it.
        reason: &'static str,
    },
    /// Writing to the destination failed.
    Io {
        /// Category of the underlying I/O failure.
        kind: io::ErrorKind,
        /// Message of the underlying I/O failure.
        message: String,
    },
}

impl fmt::Display for StepError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "cannot export a B-rep with no shells"),
            Self::InvalidTolerance { value } => {
                write!(f, "invalid linear tolerance for STEP uncertainty: {value}")
            }
            Self::InvalidColour { shell, colour } => write!(
                f,
                "invalid colour for shell {shell}: components must be finite and in 0..=1, got {colour:?}"
            ),
            Self::ColourCountMismatch { expected, actual } => write!(
                f,
                "colour count mismatch: expected one colour per shell ({expected}), got {actual}"
            ),
            Self::NameCountMismatch { expected, actual } => write!(
                f,
                "product name count mismatch: expected empty slice or one name per shell ({expected}), got {actual}"
            ),
            Self::Unsupported { entity } => {
                write!(f, "unsupported STEP geometry: {entity}")
            }
            Self::Degenerate { entity } => write!(f, "degenerate STEP geometry: {entity}"),
            Self::Invalid {
                entity,
                index,
                reason,
            } => write!(f, "{entity} {index}: {reason}"),
            Self::Io { message, .. } => write!(f, "failed to write STEP file: {message}"),
        }
    }
}

impl std::error::Error for StepError {}

/// The arena indices reachable from the shells, in scan order.
#[derive(Default)]
struct Used {
    vertices: BTreeSet<usize>,
    curves: BTreeSet<usize>,
    surfaces: BTreeSet<usize>,
    edges: BTreeSet<usize>,
    coedges: BTreeSet<usize>,
    loops: BTreeSet<usize>,
    faces: BTreeSet<usize>,
}

fn invalid(entity: &'static str, index: usize, reason: &'static str) -> StepError {
    StepError::Invalid {
        entity,
        index,
        reason,
    }
}

/// Check the per-shell colours slice: exactly one entry per shell, and
/// every `Some` component finite and within `0..=1`.
fn validate_colours(brep: &Brep, colours: &[Option<(f64, f64, f64)>]) -> Result<(), StepError> {
    if colours.len() != brep.shells.len() {
        return Err(StepError::ColourCountMismatch {
            expected: brep.shells.len(),
            actual: colours.len(),
        });
    }
    for (shell, colour) in colours.iter().enumerate() {
        if let Some((red, green, blue)) = colour {
            let bad = [red, green, blue]
                .iter()
                .any(|component| !component.is_finite() || !(0.0..=1.0).contains(*component));
            if bad {
                return Err(StepError::InvalidColour {
                    shell,
                    colour: (*red, *green, *blue),
                });
            }
        }
    }
    Ok(())
}

/// Resolve the effective per-shell product/solid names for
/// [`write_step_multi_product`]: an empty slice (or an empty entry) keeps
/// the default `PlumbSolidN` name for that shell.
fn resolve_product_names(brep: &Brep, names: &[String]) -> Result<Vec<String>, StepError> {
    if !names.is_empty() && names.len() != brep.shells.len() {
        return Err(StepError::NameCountMismatch {
            expected: brep.shells.len(),
            actual: names.len(),
        });
    }
    Ok((0..brep.shells.len())
        .map(|index| {
            let default = format!("PlumbSolid{}", index + 1);
            match names.get(index) {
                Some(name) if !name.is_empty() => name.clone(),
                _ => default,
            }
        })
        .collect())
}

/// The `DRAUGHTING_PRE_DEFINED_COLOUR` name OCCT's STEPCAF writer emits for
/// an exact corner colour, verified empirically against OCP: only the
/// eight `0`/`1` component combinations are named; every other colour is
/// written as `COLOUR_RGB`.
fn predefined_colour_name(colour: (f64, f64, f64)) -> Option<&'static str> {
    let (red, green, blue) = colour;
    let corner = |c: f64| c == 0.0 || c == 1.0;
    if !(corner(red) && corner(green) && corner(blue)) {
        return None;
    }
    Some(match (red == 1.0, green == 1.0, blue == 1.0) {
        (true, false, false) => "red",
        (false, true, false) => "green",
        (false, false, true) => "blue",
        (true, true, false) => "yellow",
        (true, false, true) => "magenta",
        (false, true, true) => "cyan",
        (false, false, false) => "black",
        (true, true, true) => "white",
    })
}

/// Encode a linear RGB component as sRGB, matching OCCT's STEP
/// `COLOUR_RGB` output (its XCAF reader decodes sRGB back to linear, so
/// this round-trips the caller's linear colour through OCCT).
fn linear_to_srgb(component: f64) -> f64 {
    // numeric-const: sRGB EOTF breakpoint between the linear and power segments
    const SRGB_BREAK: f64 = 0.0031308;
    if component <= SRGB_BREAK {
        // numeric-const: sRGB EOTF linear-segment slope
        12.92 * component
    } else {
        // numeric-const: sRGB EOTF offset, scale and exponent (1/2.4)
        1.055 * component.powf(1.0 / 2.4) - 0.055
    }
}

/// Collect every entity reachable from a shell, checking index ranges.
fn collect_used(brep: &Brep) -> Result<Used, StepError> {
    if brep.shells.is_empty() {
        return Err(StepError::Empty);
    }
    let mut used = Used::default();
    for (shell_index, shell) in brep.shells.iter().enumerate() {
        if shell.faces.is_empty() {
            return Err(invalid("shell", shell_index, "shell has no faces"));
        }
        for face in &shell.faces {
            let index = face.index();
            if index >= brep.faces.len() {
                return Err(invalid("face", index, "shell references a missing face"));
            }
            used.faces.insert(index);
        }
    }
    for &face_index in &used.faces.clone() {
        let face = &brep.faces[face_index];
        if face.surface.index() >= brep.surfaces.len() {
            return Err(invalid(
                "face",
                face_index,
                "face references a missing surface",
            ));
        }
        used.surfaces.insert(face.surface.index());
        if face.loops.is_empty() {
            return Err(invalid("face", face_index, "face has no loops"));
        }
        for loop_id in &face.loops {
            let index = loop_id.index();
            if index >= brep.loops.len() {
                return Err(invalid("loop", index, "face references a missing loop"));
            }
            used.loops.insert(index);
        }
    }
    for &loop_index in &used.loops.clone() {
        let loop_ = &brep.loops[loop_index];
        if loop_.coedges.is_empty() {
            return Err(invalid("loop", loop_index, "loop has no coedges"));
        }
        for coedge in &loop_.coedges {
            let index = coedge.index();
            if index >= brep.coedges.len() {
                return Err(invalid("coedge", index, "loop references a missing coedge"));
            }
            used.coedges.insert(index);
        }
    }
    for &coedge_index in &used.coedges.clone() {
        let index = brep.coedges[coedge_index].edge.index();
        if index >= brep.edges.len() {
            return Err(invalid("edge", index, "coedge references a missing edge"));
        }
        used.edges.insert(index);
    }
    for &edge_index in &used.edges.clone() {
        let edge = &brep.edges[edge_index];
        let curve = edge.curve.index();
        if curve >= brep.curves.len() {
            return Err(invalid("curve", curve, "edge references a missing curve"));
        }
        used.curves.insert(curve);
        for vertex in [edge.v0, edge.v1] {
            let index = vertex.index();
            if index >= brep.vertices.len() {
                return Err(invalid("vertex", index, "edge references a missing vertex"));
            }
            used.vertices.insert(index);
        }
    }
    Ok(used)
}

fn finite(v: Vec3) -> bool {
    v.is_finite()
}

/// Reject reachable geometry outside the analytic + line/circle/ellipse subset.
fn validate_geometry(brep: &Brep, used: &Used) -> Result<(), StepError> {
    for &index in &used.vertices {
        if !finite(brep.vertices[index].point) {
            return Err(StepError::Degenerate {
                entity: format!("vertex {index}"),
            });
        }
    }
    for &index in &used.surfaces {
        match &brep.surfaces[index] {
            SurfaceGeom::Plane(plane) => {
                let bad = !finite(plane.origin)
                    || !finite(plane.u_axis)
                    || !finite(plane.v_axis)
                    || plane.u_axis.cross(plane.v_axis).normalized().is_none();
                if bad {
                    return Err(StepError::Degenerate {
                        entity: format!("surface {index} (Plane)"),
                    });
                }
            }
            SurfaceGeom::Cylinder(cylinder) => {
                let radius_ok = cylinder.radius.is_finite() && cylinder.radius > 0.0;
                // e1 must have a component perpendicular to the axis, or no
                // placement frame can be built from it.
                let frame_ok = cylinder.axis.normalized().is_some()
                    && (cylinder.e1 - cylinder.axis * cylinder.e1.dot(cylinder.axis))
                        .normalized()
                        .is_some();
                let bad = !radius_ok
                    || !frame_ok
                    || !finite(cylinder.origin)
                    || !finite(cylinder.axis)
                    || !finite(cylinder.e1)
                    || !finite(cylinder.e2);
                if bad {
                    return Err(StepError::Degenerate {
                        entity: format!("surface {index} (Cylinder)"),
                    });
                }
            }
            SurfaceGeom::Cone(cone) => {
                // STEP semi-angle is pi/2 - half_angle and must lie in
                // (0, pi/2). placement() falls back to an arbitrary basis
                // when e1 is parallel to the axis, so only the axis itself
                // must be usable.
                let half_angle_ok = cone.half_angle.is_finite()
                    && cone.half_angle > 0.0
                    && cone.half_angle < std::f64::consts::FRAC_PI_2;
                let bad = !half_angle_ok
                    || cone.axis.normalized().is_none()
                    || !finite(cone.apex)
                    || !finite(cone.axis)
                    || !finite(cone.e1)
                    || !finite(cone.e2);
                if bad {
                    return Err(StepError::Degenerate {
                        entity: format!("surface {index} (Cone)"),
                    });
                }
            }
            SurfaceGeom::Sphere(sphere) => {
                let radius_ok = sphere.radius.is_finite() && sphere.radius > 0.0;
                let bad = !radius_ok
                    || sphere.axis.normalized().is_none()
                    || !finite(sphere.center)
                    || !finite(sphere.e1)
                    || !finite(sphere.e2)
                    || !finite(sphere.axis);
                if bad {
                    return Err(StepError::Degenerate {
                        entity: format!("surface {index} (Sphere)"),
                    });
                }
            }
            SurfaceGeom::Torus(torus) => {
                let radii_ok = torus.major.is_finite()
                    && torus.major > 0.0
                    && torus.minor.is_finite()
                    && torus.minor > 0.0;
                let bad = !radii_ok
                    || torus.axis.normalized().is_none()
                    || !finite(torus.center)
                    || !finite(torus.e1)
                    || !finite(torus.e2)
                    || !finite(torus.axis);
                if bad {
                    return Err(StepError::Degenerate {
                        entity: format!("surface {index} (Torus)"),
                    });
                }
            }
        }
    }
    for &index in &used.curves {
        match &brep.curves[index] {
            CurveGeom::Line(line) => {
                let bad = !finite(line.origin)
                    || !finite(line.direction)
                    || line.direction.normalized().is_none();
                if bad {
                    return Err(StepError::Degenerate {
                        entity: format!("curve {index} (Line)"),
                    });
                }
            }
            CurveGeom::Circle(circle) => {
                let radius_ok = circle.radius.is_finite() && circle.radius > 0.0;
                let bad = !radius_ok
                    || !finite(circle.center)
                    || !finite(circle.u_axis)
                    || !finite(circle.v_axis)
                    || circle.u_axis.cross(circle.v_axis).normalized().is_none();
                if bad {
                    return Err(StepError::Degenerate {
                        entity: format!("curve {index} (Circle)"),
                    });
                }
            }
            CurveGeom::Ellipse(ellipse) => {
                let axes_ok = ellipse.a.is_finite()
                    && ellipse.a > 0.0
                    && ellipse.b.is_finite()
                    && ellipse.b > 0.0;
                let bad = !axes_ok
                    || !finite(ellipse.center)
                    || !finite(ellipse.u_axis)
                    || !finite(ellipse.v_axis)
                    || ellipse.u_axis.cross(ellipse.v_axis).normalized().is_none();
                if bad {
                    return Err(StepError::Degenerate {
                        entity: format!("curve {index} (Ellipse)"),
                    });
                }
            }
        }
    }
    for &index in &used.edges {
        let edge = &brep.edges[index];
        if !edge.t0.is_finite() || !edge.t1.is_finite() || edge.t0 == edge.t1 {
            return Err(StepError::Degenerate {
                entity: format!("edge {index}"),
            });
        }
    }
    Ok(())
}

/// Format a finite `f64` as a STEP Part 21 real: shortest round-trip decimal
/// (Rust's `Display`) with a decimal point guaranteed.
fn fmt_real(value: f64) -> String {
    if value == 0.0 {
        return "0.0".to_string();
    }
    let text = format!("{value}");
    if text.contains('.') {
        text
    } else {
        format!("{text}.0")
    }
}

fn fmt_vec(p: Vec3) -> String {
    format!("({},{},{})", fmt_real(p.x), fmt_real(p.y), fmt_real(p.z))
}

const fn fmt_bool(value: bool) -> &'static str {
    if value { ".T." } else { ".F." }
}

fn fmt_refs(ids: &[usize]) -> String {
    ids.iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<String>>()
        .join(",")
}

/// Cap on the samples in one emitted pcurve; beyond it the edge falls back
/// to its bare master curve rather than bloating the file.
const MAX_PCURVE_SAMPLES: usize = 65_536; // numeric-const: pcurve sample cap
/// Deepest bisection when fitting a pcurve (as in `CurveSamples`).
const PCURVE_MAX_DEPTH: u32 = 40; // numeric-const: bisection depth cap
/// A sample whose `Surface::param_metric` is at most this fraction of the
/// edge's maximum is degenerate (a pole/apex), so its periodic coordinate
/// is meaningless and is copied from the nearest regular sample.
const DEGENERATE_METRIC: f64 = 1e-9; // numeric-const: relative degeneracy threshold
/// A periodic coordinate varying by at most this over an edge counts as
/// constant when building the period-shifted seam copy.
const SEAM_CONSTANT_EPS: f64 = 1e-9; // numeric-const: seam constancy threshold

/// One sample of a pcurve: the edge parameter, the raw `Surface::invert`
/// result, the periodic-unwrapped parameter point, and the 3D edge point.
#[derive(Clone)]
struct PcurveSample {
    t: f64,
    raw: Vec2,
    uv: Vec2,
    point: Vec3,
}

/// A `(t, raw uv, 3D point)` probe, before periodic unwrapping assigns the
/// parameter point.
struct RawSample {
    t: f64,
    raw: Vec2,
    point: Vec3,
}

/// Probe the edge curve at `t` and invert the point on `surface`. Returns
/// `None` when the point is non-finite, has no inverse, or lies further
/// than `threshold` from the surface (the edge is not on this face).
fn raw_pcurve_sample(
    curve: &CurveGeom,
    surface: &SurfaceGeom,
    t: f64,
    threshold: f64,
) -> Option<RawSample> {
    let point = curve.eval(t);
    if !finite(point) || !t.is_finite() {
        return None;
    }
    let raw = surface.invert(point)?;
    if !raw.is_finite() {
        return None;
    }
    let on_surface = surface.eval(raw);
    if !finite(on_surface) || on_surface.distance(point) > threshold {
        return None;
    }
    Some(RawSample { t, raw, point })
}

/// The unwrapped parameter point of `raw` chained after `left`.
fn chained_uv(
    raw: Vec2,
    left_raw: Vec2,
    left_uv: Vec2,
    periods: (Option<f64>, Option<f64>),
) -> Vec2 {
    left_uv + wrap_delta(raw - left_raw, periods)
}

/// Recursively bisect the edge segment `(left, right]` until the mapped
/// midpoint deviation of the uv chord is at most `target` (the pcurve
/// sagitta measured through the surface: `surface.eval(chord_mid)` versus
/// the true edge midpoint). Samples are appended in parameter order; the
/// right endpoint's unwrapped point is chained after its segment's left
/// neighbour, so a closed periodic edge accumulates a whole period.
#[allow(clippy::too_many_arguments)]
fn subdivide_pcurve(
    curve: &CurveGeom,
    surface: &SurfaceGeom,
    left: &PcurveSample,
    right: &RawSample,
    target: f64,
    threshold: f64,
    depth: u32,
    out: &mut Vec<PcurveSample>,
) -> Option<()> {
    let periods = surface.periods();
    let right_uv = chained_uv(right.raw, left.raw, left.uv, periods);
    let tm = 0.5 * (left.t + right.t);
    if depth >= PCURVE_MAX_DEPTH || tm == left.t || tm == right.t {
        // Cannot bisect further; accept only if the chord already meets
        // the target at its midpoint (checked against the true midpoint,
        // which we can still probe when `tm` is strictly inside).
        if tm > left.t.min(right.t) && tm < left.t.max(right.t) {
            let mid = raw_pcurve_sample(curve, surface, tm, threshold)?;
            let chord_mid = left.uv.lerp(right_uv, 0.5);
            if surface.eval(chord_mid).distance(mid.point) > target {
                return None;
            }
        }
        out.push(PcurveSample {
            t: right.t,
            raw: right.raw,
            uv: right_uv,
            point: right.point,
        });
        return if out.len() <= MAX_PCURVE_SAMPLES {
            Some(())
        } else {
            None
        };
    }
    let mid_raw = raw_pcurve_sample(curve, surface, tm, threshold)?;
    let mid = PcurveSample {
        t: tm,
        raw: mid_raw.raw,
        uv: chained_uv(mid_raw.raw, left.raw, left.uv, periods),
        point: mid_raw.point,
    };
    let chord_mid = left.uv.lerp(right_uv, 0.5);
    if surface.eval(chord_mid).distance(mid.point) <= target {
        out.push(PcurveSample {
            t: right.t,
            raw: right.raw,
            uv: right_uv,
            point: right.point,
        });
        return if out.len() <= MAX_PCURVE_SAMPLES {
            Some(())
        } else {
            None
        };
    }
    let mid_as_raw = RawSample {
        t: mid.t,
        raw: mid.raw,
        point: mid.point,
    };
    subdivide_pcurve(
        curve,
        surface,
        left,
        &mid_as_raw,
        target,
        threshold,
        depth + 1,
        out,
    )?;
    subdivide_pcurve(
        curve,
        surface,
        &mid,
        right,
        target,
        threshold,
        depth + 1,
        out,
    )
}

/// Repair periodic coordinates at degenerate samples (poles, apices),
/// where `invert` returns an arbitrary azimuth: copy each periodic
/// coordinate from the nearest regular sample (previous preferred).
/// Returns `false` when every sample is degenerate.
fn fix_degenerate_pcurve(samples: &mut [PcurveSample], surface: &SurfaceGeom) -> bool {
    let periods = surface.periods();
    let metrics: Vec<f64> = samples
        .iter()
        .map(|s| surface.param_metric(s.raw))
        .collect();
    let max_metric = metrics.iter().copied().fold(0.0_f64, f64::max);
    if max_metric == 0.0 || !max_metric.is_finite() {
        return false;
    }
    let degenerate: Vec<bool> = metrics
        .iter()
        .map(|m| *m <= max_metric * DEGENERATE_METRIC)
        .collect();
    if degenerate.iter().all(|d| *d) {
        return false;
    }
    // Snapshot sources first: a repaired sample must not become a source.
    let snapshot: Vec<(Vec2, Vec2)> = samples.iter().map(|s| (s.raw, s.uv)).collect();
    for (index, is_degenerate) in degenerate.iter().enumerate() {
        if !is_degenerate {
            continue;
        }
        let source = (0..index)
            .rev()
            .find(|&j| !degenerate[j])
            .or_else(|| ((index + 1)..samples.len()).find(|&j| !degenerate[j]));
        let Some(source) = source else {
            return false;
        };
        let (source_raw, source_uv) = snapshot[source];
        if periods.0.is_some() {
            samples[index].uv.x = source_uv.x;
            samples[index].raw.x = source_raw.x;
        }
        if periods.1.is_some() {
            samples[index].uv.y = source_uv.y;
            samples[index].raw.y = source_raw.y;
        }
    }
    true
}

/// Fit the pcurve of `edge` on `face`'s surface as uv samples along the
/// edge parameter (always in the master-curve direction `t0 -> t1`).
///
/// Sampling is adaptive bisection on the mapped midpoint deviation:
/// every emitted segment deviates from the true edge, after mapping
/// through the surface, by at most `tol.len / 4` at its midpoint.
/// Returns `None` (fall back to the bare master curve for the whole edge)
/// when the curve is not a line/circle/ellipse, an `invert` fails, a
/// sample lies off the surface by more than the widest stored tolerance,
/// the fit exceeds [`MAX_PCURVE_SAMPLES`], or every sample is degenerate.
fn compute_pcurve_samples(
    brep: &Brep,
    edge_index: usize,
    face_index: usize,
    tol: Tol,
) -> Option<Vec<PcurveSample>> {
    let edge = brep.edges.get(edge_index)?;
    let face = brep.faces.get(face_index)?;
    let surface = brep.surfaces.get(face.surface.index())?;
    let curve = brep.curves.get(edge.curve.index())?;
    match curve {
        CurveGeom::Line(_) | CurveGeom::Circle(_) | CurveGeom::Ellipse(_) => {}
    }
    let threshold = tol.len.max(edge.tol).max(face.tol);
    let target = tol.len / 4.0;
    let first_raw = raw_pcurve_sample(curve, surface, edge.t0, threshold)?;
    let last_raw = raw_pcurve_sample(curve, surface, edge.t1, threshold)?;
    let first = PcurveSample {
        t: edge.t0,
        raw: first_raw.raw,
        uv: first_raw.raw,
        point: first_raw.point,
    };
    let mut samples = vec![first.clone()];
    subdivide_pcurve(
        curve,
        surface,
        &first,
        &last_raw,
        target,
        threshold,
        0,
        &mut samples,
    )?;
    if !fix_degenerate_pcurve(&mut samples, surface) {
        return None;
    }
    // Drop consecutive duplicates (zero-length segments carry no geometry
    // and would repeat a knot value).
    let mut deduped: Vec<PcurveSample> = Vec::with_capacity(samples.len());
    for sample in samples {
        if deduped
            .last()
            .is_some_and(|last: &PcurveSample| last.uv == sample.uv)
        {
            continue;
        }
        deduped.push(sample);
    }
    if deduped.len() < 2 || deduped.len() > MAX_PCURVE_SAMPLES {
        return None;
    }
    Some(deduped)
}

/// The period-shifted copy of a pcurve used twice by one face (a seam):
/// the same samples with the constant periodic coordinate shifted by one
/// period (the `u = 2π` side of a cylinder seam, the `v = 2π` side of a
/// torus major circle, ...). `None` when no periodic coordinate is
/// constant along the edge.
fn shifted_seam_copy(samples: &[PcurveSample], surface: &SurfaceGeom) -> Option<Vec<PcurveSample>> {
    let (period_u, period_v) = surface.periods();
    let range = |pick: fn(&Vec2) -> f64| {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for sample in samples {
            let value = pick(&sample.uv);
            lo = lo.min(value);
            hi = hi.max(value);
        }
        hi - lo
    };
    let mut shifted: Vec<PcurveSample> = samples.to_vec();
    if let Some(period) = period_u {
        if range(|uv| uv.x) <= SEAM_CONSTANT_EPS {
            for sample in &mut shifted {
                sample.uv.x += period;
            }
            return Some(shifted);
        }
    }
    if let Some(period) = period_v {
        if range(|uv| uv.y) <= SEAM_CONSTANT_EPS {
            for sample in &mut shifted {
                sample.uv.y += period;
            }
            return Some(shifted);
        }
    }
    None
}

/// Format `value` as a STEP Part 21 string literal (ISO 10303-21 §6.3.3):
/// wrapped in apostrophes, with an embedded apostrophe doubled (`''`) and
/// an embedded reverse solidus (backslash) doubled (`\\`).
fn fmt_step_string(value: &str) -> String {
    let mut out = String::with_capacity(value.len() + 2);
    out.push('\'');
    for ch in value.chars() {
        match ch {
            '\'' => out.push_str("''"),
            '\\' => out.push_str("\\\\"),
            _ => out.push(ch),
        }
    }
    out.push('\'');
    out
}

/// Accumulates Part 21 entity bodies in allocation order; the body at
/// position `i` is `#(i + 1)`.
#[derive(Default)]
struct Entities {
    bodies: Vec<String>,
}

impl Entities {
    fn push(&mut self, body: String) -> usize {
        self.bodies.push(body);
        self.bodies.len()
    }

    fn point(&mut self, p: Vec3) -> usize {
        self.push(format!("CARTESIAN_POINT('',{})", fmt_vec(p)))
    }

    fn point2(&mut self, p: Vec2) -> usize {
        let coords = format!("({},{})", fmt_real(p.x), fmt_real(p.y));
        self.push(format!("CARTESIAN_POINT('',{coords})"))
    }

    fn direction(&mut self, d: Vec3, entity: &str) -> Result<usize, StepError> {
        let d = d.normalized().ok_or_else(|| StepError::Degenerate {
            entity: entity.to_string(),
        })?;
        Ok(self.push(format!("DIRECTION('',{})", fmt_vec(d))))
    }

    /// `AXIS2_PLACEMENT_3D` with location `origin`, z-axis `z` and
    /// ref-direction (local x-axis) `x`, orthonormalised against `z`.
    fn placement(
        &mut self,
        origin: Vec3,
        x: Vec3,
        z: Vec3,
        entity: &str,
    ) -> Result<usize, StepError> {
        let z_unit = z.normalized().ok_or_else(|| StepError::Degenerate {
            entity: entity.to_string(),
        })?;
        // Rebuild a right-handed frame: drop the component of the stored
        // x-direction along z, renormalise, and let STEP derive y = z x x.
        // When the stored x is parallel to z, fall back to any basis vector.
        let projected = x - z_unit * x.dot(z_unit);
        let x_unit = match projected.normalized() {
            Some(unit) => unit,
            None => z_unit
                .orthonormal_basis()
                .map(|(u, _, _)| u)
                .ok_or_else(|| StepError::Degenerate {
                    entity: entity.to_string(),
                })?,
        };
        let location = self.point(origin);
        let axis = self.direction(z_unit, entity)?;
        let reference = self.direction(x_unit, entity)?;
        Ok(self.push(format!(
            "AXIS2_PLACEMENT_3D('',#{location},#{axis},#{reference})"
        )))
    }
}

/// Write `brep` as a STEP AP214 (`AUTOMOTIVE_DESIGN`) file.
///
/// One `CLOSED_SHELL`/`MANIFOLD_SOLID_BREP` is emitted per shell, in shell
/// order, each named `PlumbSolid1`, `PlumbSolid2`, ... in that order (the
/// name is shared by the shell and its solid; the shared `PRODUCT` keeps
/// its existing `plumb 1` name). Other named entities are written with an
/// empty name. Only entities reachable from a shell are written, in arena scan
/// order, with deterministic entity numbers. The linear tolerance
/// `tol.len` becomes the file's `DISTANCE_ACCURACY_VALUE` uncertainty
/// (there is no per-file tolerance stored on the B-rep). Units are
/// millimetres. The whole file is built in memory first, so a rejected
/// B-rep writes nothing. No styling entities are emitted; see
/// [`write_step_with_colours`] for optional per-solid colours.
pub fn write_step(brep: &Brep, tol: Tol, out: &mut impl Write) -> Result<(), StepError> {
    write_step_inner(brep, tol, None, None, out)
}

/// Write `brep` as a STEP AP214 file like [`write_step`], with optional
/// per-solid colours given in shell order.
///
/// `colours` must have exactly one entry per shell: `Some((red, green,
/// blue))` styles that shell's `MANIFOLD_SOLID_BREP` with the styling
/// chain OCCT's `STEPCAFControl_Writer` emits for a coloured XCAF label
/// (verified against OCP): a `STYLED_ITEM('color', ...)` whose
/// `PRESENTATION_STYLE_ASSIGNMENT` holds a `SURFACE_STYLE_USAGE(.BOTH.,
/// ...)` -> `SURFACE_SIDE_STYLE` -> `SURFACE_STYLE_FILL_AREA` ->
/// `FILL_AREA_STYLE` -> `FILL_AREA_STYLE_COLOUR` chain and a matching
/// `CURVE_STYLE`, both referencing one colour entity, linked by a
/// per-styled-item `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION`
/// sharing the file's geometric context. (A bare `COLOUR_RGB` directly in
/// the assignment — the previous form — is not recovered by OCCT's XCAF
/// reader.) The colour entity is a `DRAUGHTING_PRE_DEFINED_COLOUR` for
/// the eight exact `0`/`1` corner colours OCCT names (`red`, `green`,
/// `blue`, `yellow`, `magenta`, `cyan`, `black`, `white`) and otherwise a
/// `COLOUR_RGB` whose components are the sRGB encoding of the caller's
/// linear values, which is what OCCT writes and decodes back. When at
/// least one entry is `Some`, the file uses the per-shell product
/// structure of [`write_step_multi_product`] (with default
/// `PlumbSolidN` names): verified against OCP, a colour styled onto a
/// solid inside a single shared product is recovered by
/// `XCAFDoc_ColorTool.GetColor` only for that solid subshape, whereas
/// with one product per shell each XCAF label's shape is the solid
/// itself and `GetColor` recovers the colour for the label. An
/// all-`None` slice keeps the single-product form.
/// `None` leaves the solid unstyled. Components are linear RGB values and
/// must be finite and within `0..=1`. A wrong slice length is
/// [`StepError::ColourCountMismatch`] and an out-of-range component is
/// [`StepError::InvalidColour`]; both are rejected (nothing is written),
/// as are all the rejections documented on [`write_step`]. An all-`None`
/// slice (or a slice with no `Some` at all) emits no styling entities and
/// is byte-identical to [`write_step`].
pub fn write_step_with_colours(
    brep: &Brep,
    tol: Tol,
    colours: &[Option<(f64, f64, f64)>],
    out: &mut impl Write,
) -> Result<(), StepError> {
    // Any styled solid: per-shell products (OCCT's coloured-export
    // structure) so XCAF colours attach to root labels; all-None keeps
    // the byte-identical single-product default form.
    let names: Option<&[String]> = if colours.iter().any(|colour| colour.is_some()) {
        Some(&[])
    } else {
        None
    };
    write_step_inner(brep, tol, Some(colours), names, out)
}

/// Write `brep` as a STEP AP214 file with one `PRODUCT` per shell, like
/// OCCT's `STEPCAFControl_Writer` export of multiple XCAF shape labels:
/// each shell gets its own `PRODUCT`, `ADVANCED_BREP_SHAPE_REPRESENTATION`
/// (placement + that shell's solid) and `SHAPE_DEFINITION_REPRESENTATION`,
/// so AP214 readers see one root per shell (`NbRootsForTransfer` equals
/// the shell count) with volumes summing to the whole B-rep. The products
/// are not linked by any assembly (`NEXT_ASSEMBLY_USAGE_OCCURRENCE`)
/// structure, mirroring OCCT's `AsIs` transfer of top-level labels.
///
/// `names` gives each product's name in shell order; it may be empty
/// (every product takes the default `PlumbSolidN` name, also used for an
/// empty entry) or have exactly one entry per shell, otherwise
/// [`StepError::NameCountMismatch`] is returned and nothing is written.
/// All other rejections are as documented on [`write_step`].
pub fn write_step_multi_product(
    brep: &Brep,
    tol: Tol,
    names: &[String],
    out: &mut impl Write,
) -> Result<(), StepError> {
    write_step_inner(brep, tol, None, Some(names), out)
}

/// Write `brep` as a STEP AP214 file with one `PRODUCT` per shell
/// ([`write_step_multi_product`]) and per-shell colours
/// ([`write_step_with_colours`]) combined: caller-supplied product
/// names (empty slice or empty entry = default `PlumbSolidN`) and one
/// optional colour per shell, in shell order. Both count checks apply
/// ([`StepError::NameCountMismatch`], [`StepError::ColourCountMismatch`],
/// [`StepError::InvalidColour`]); nothing is written on error.
pub fn write_step_named_coloured(
    brep: &Brep,
    tol: Tol,
    names: &[String],
    colours: &[Option<(f64, f64, f64)>],
    out: &mut impl Write,
) -> Result<(), StepError> {
    if colours.iter().any(|colour| colour.is_some()) || !names.is_empty() {
        write_step_inner(brep, tol, Some(colours), Some(names), out)
    } else {
        write_step_inner(brep, tol, None, None, out)
    }
}

#[allow(clippy::type_complexity)]
fn write_step_inner(
    brep: &Brep,
    tol: Tol,
    colours: Option<&[Option<(f64, f64, f64)>]>,
    names: Option<&[String]>,
    out: &mut impl Write,
) -> Result<(), StepError> {
    if !tol.len.is_finite() || tol.len <= 0.0 {
        return Err(StepError::InvalidTolerance { value: tol.len });
    }
    if let Some(colours) = colours {
        validate_colours(brep, colours)?;
    }
    let solid_names = match names {
        Some(names) => resolve_product_names(brep, names)?,
        None => (0..brep.shells.len())
            .map(|index| format!("PlumbSolid{}", index + 1))
            .collect(),
    };
    let used = collect_used(brep)?;
    validate_geometry(brep, &used)?;

    let mut entities = Entities::default();

    // Vertices.
    let mut vertex_ids: Vec<Option<usize>> = vec![None; brep.vertices.len()];
    for &index in &used.vertices {
        let point = entities.point(brep.vertices[index].point);
        let vertex = entities.push(format!("VERTEX_POINT('',#{point})"));
        vertex_ids[index] = Some(vertex);
    }

    // Curves.
    let mut curve_ids: Vec<Option<usize>> = vec![None; brep.curves.len()];
    for &index in &used.curves {
        let entity = format!("curve {index}");
        let id = match &brep.curves[index] {
            CurveGeom::Line(line) => {
                let point = entities.point(line.origin);
                let direction = entities.direction(line.direction, &entity)?;
                let vector = entities.push(format!("VECTOR('',#{direction},{})", fmt_real(1.0)));
                entities.push(format!("LINE('',#{point},#{vector})"))
            }
            CurveGeom::Circle(circle) => {
                let normal = circle.u_axis.cross(circle.v_axis);
                let placement =
                    entities.placement(circle.center, circle.u_axis, normal, &entity)?;
                entities.push(format!(
                    "CIRCLE('',#{placement},{})",
                    fmt_real(circle.radius)
                ))
            }
            CurveGeom::Ellipse(ellipse) => {
                // `eval(t) = centre + u*a*cos t + v*b*sin t`, so the STEP
                // placement (ref_direction = u, axis = u x v, derived
                // y = v) carries semi-axis a along ref_direction and b
                // along the derived y-axis, exactly the ELLIPSE argument
                // order. The edge `same_sense` below is generic (the
                // eccentric parameter increases exactly when t1 > t0).
                let normal = ellipse.u_axis.cross(ellipse.v_axis);
                let placement =
                    entities.placement(ellipse.center, ellipse.u_axis, normal, &entity)?;
                entities.push(format!(
                    "ELLIPSE('',#{placement},{},{})",
                    fmt_real(ellipse.a),
                    fmt_real(ellipse.b)
                ))
            }
        };
        curve_ids[index] = Some(id);
    }

    // Surfaces.
    let mut surface_ids: Vec<Option<usize>> = vec![None; brep.surfaces.len()];
    for &index in &used.surfaces {
        let entity = format!("surface {index}");
        let id = match &brep.surfaces[index] {
            SurfaceGeom::Plane(plane) => {
                let normal = plane.u_axis.cross(plane.v_axis);
                let placement = entities.placement(plane.origin, plane.u_axis, normal, &entity)?;
                entities.push(format!("PLANE('',#{placement})"))
            }
            SurfaceGeom::Cylinder(cylinder) => {
                let placement =
                    entities.placement(cylinder.origin, cylinder.e1, cylinder.axis, &entity)?;
                entities.push(format!(
                    "CYLINDRICAL_SURFACE('',#{placement},{})",
                    fmt_real(cylinder.radius)
                ))
            }
            SurfaceGeom::Cone(cone) => {
                // STEP places the conical surface origin on the axis, with
                // `radius` the radius in that plane and `semi_angle` the
                // generatrix angle from the axis, the axis pointing away
                // from the apex (direction of increasing radius) — the
                // same sense as Plumb's axis. Plumb's half_angle is from
                // the radial plane, so semi_angle = pi/2 - half_angle.
                // Use the reference circle at slant distance 1 from the
                // apex: axial offset sin(half_angle), radius cos(half_angle).
                let axis = cone
                    .axis
                    .normalized()
                    .ok_or_else(|| StepError::Degenerate {
                        entity: format!("surface {index} (Cone)"),
                    })?;
                let (sin_h, cos_h) = cone.half_angle.sin_cos();
                let origin = cone.apex + axis * sin_h;
                let semi_angle = std::f64::consts::FRAC_PI_2 - cone.half_angle;
                if !origin.is_finite()
                    || (cos_h.partial_cmp(&(0.0)) != Some(std::cmp::Ordering::Greater))
                    || (semi_angle.partial_cmp(&(0.0)) != Some(std::cmp::Ordering::Greater))
                {
                    return Err(StepError::Degenerate {
                        entity: format!("surface {index} (Cone)"),
                    });
                }
                let placement = entities.placement(origin, cone.e1, axis, &entity)?;
                entities.push(format!(
                    "CONICAL_SURFACE('',#{placement},{},{})",
                    fmt_real(cos_h),
                    fmt_real(semi_angle)
                ))
            }
            SurfaceGeom::Sphere(sphere) => {
                let placement =
                    entities.placement(sphere.center, sphere.e1, sphere.axis, &entity)?;
                entities.push(format!(
                    "SPHERICAL_SURFACE('',#{placement},{})",
                    fmt_real(sphere.radius)
                ))
            }
            SurfaceGeom::Torus(torus) => {
                let placement = entities.placement(torus.center, torus.e1, torus.axis, &entity)?;
                entities.push(format!(
                    "TOROIDAL_SURFACE('',#{placement},{},{})",
                    fmt_real(torus.major),
                    fmt_real(torus.minor)
                ))
            }
        };
        surface_ids[index] = Some(id);
    }

    // Edge geometry: the master curve wrapped in a SURFACE_CURVE (or
    // SEAM_CURVE for an edge a face uses twice) carrying one PCURVE per
    // (edge, face) use, cached per pair. This mirrors OCCT's own export:
    // a single EDGE_CURVE per edge stays shared by both faces (duplicating
    // it per face would break edge sharing for readers), while the
    // associated-geometry list holds each face's pcurve. Each pcurve is a
    // degree-1 B-spline through uv samples (see `compute_pcurve_samples`
    // for the deviation bound). When any face's pcurve cannot be fitted,
    // the whole edge falls back to its bare master curve.
    let mut edge_faces: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut edge_face_uses: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for &face_index in &used.faces {
        let face = &brep.faces[face_index];
        for loop_id in &face.loops {
            for coedge_id in &brep.loops[loop_id.index()].coedges {
                let edge_index = brep.coedges[coedge_id.index()].edge.index();
                *edge_face_uses.entry((edge_index, face_index)).or_insert(0) += 1;
                let faces = edge_faces.entry(edge_index).or_default();
                if !faces.contains(&face_index) {
                    faces.push(face_index);
                }
            }
        }
    }
    let mut geometry_ids: Vec<Option<usize>> = vec![None; brep.edges.len()];
    for &index in &used.edges {
        let edge = &brep.edges[index];
        let Some(master) = curve_ids[edge.curve.index()] else {
            return Err(invalid("edge", index, "curve entity was not emitted"));
        };
        let mut fitted: Option<Vec<(usize, Vec<PcurveSample>)>> = Some(Vec::new());
        let mut seam = false;
        if let Some(faces) = edge_faces.get(&index) {
            for &face_index in faces {
                let Some(samples) = compute_pcurve_samples(brep, index, face_index, tol) else {
                    fitted = None;
                    break;
                };
                let face = &brep.faces[face_index];
                let surface_index = face.surface.index();
                let surface = &brep.surfaces[surface_index];
                let list = fitted.as_mut().expect("fitted is Some until fallback");
                if edge_face_uses
                    .get(&(index, face_index))
                    .copied()
                    .unwrap_or(0)
                    >= 2
                {
                    if let Some(shifted) = shifted_seam_copy(&samples, surface) {
                        list.push((surface_index, shifted));
                        seam = true;
                    }
                }
                list.push((surface_index, samples));
            }
        }
        // Drop exact duplicates (same surface, same uv samples), which
        // arise when two faces share one surface arena entry.
        if let Some(list) = &mut fitted {
            let mut unique: Vec<(usize, Vec<PcurveSample>)> = Vec::with_capacity(list.len());
            for item in list.drain(..) {
                let duplicate = unique.iter().any(|kept| {
                    kept.0 == item.0
                        && kept.1.len() == item.1.len()
                        && kept.1.iter().zip(&item.1).all(|(a, b)| a.uv == b.uv)
                });
                if !duplicate {
                    unique.push(item);
                }
            }
            *list = unique;
        }
        let geometry = match fitted {
            Some(list) if !list.is_empty() => {
                let mut pcurve_ids = Vec::with_capacity(list.len());
                for (surface_index, samples) in &list {
                    let Some(surface_id) = surface_ids[*surface_index] else {
                        return Err(invalid("edge", index, "surface entity was not emitted"));
                    };
                    let point_ids: Vec<usize> =
                        samples.iter().map(|s| entities.point2(s.uv)).collect();
                    // Degree-1 clamped knots at the samples' normalised
                    // edge parameters: end multiplicities 2, interior 1.
                    let span = edge.t1 - edge.t0;
                    let count = samples.len();
                    let mut fractions: Vec<f64> = Vec::with_capacity(count);
                    for (i, sample) in samples.iter().enumerate() {
                        let fraction = if i == 0 {
                            0.0
                        } else if i + 1 == count {
                            1.0
                        } else {
                            (sample.t - edge.t0) / span
                        };
                        fractions.push(fraction);
                    }
                    let multiplicities = (0..count)
                        .map(|i| if i == 0 || i + 1 == count { "2" } else { "1" })
                        .collect::<Vec<&str>>()
                        .join(",");
                    let knots = fractions
                        .iter()
                        .map(|f| fmt_real(*f))
                        .collect::<Vec<String>>()
                        .join(",");
                    let bspline = entities.push(format!(
                        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,({multiplicities}),({knots}),.UNSPECIFIED.)",
                        fmt_refs(&point_ids)
                    ));
                    let context = entities.push(
                        "( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE','') )"
                            .to_string(),
                    );
                    let definitional = entities.push(format!(
                        "DEFINITIONAL_REPRESENTATION('',(#{bspline}),#{context})"
                    ));
                    pcurve_ids
                        .push(entities.push(format!("PCURVE('',#{surface_id},#{definitional})")));
                }
                let wrapper = if seam { "SEAM_CURVE" } else { "SURFACE_CURVE" };
                entities.push(format!(
                    "{wrapper}('',#{master},({}),.PCURVE_S1.)",
                    fmt_refs(&pcurve_ids)
                ))
            }
            _ => master,
        };
        geometry_ids[index] = Some(geometry);
    }

    // Edges. `t0` is the parameter of `v0` and `t1` of `v1`, so the edge
    // direction (v0 to v1) agrees with the curve's parameter direction
    // exactly when t1 > t0; that agreement is EDGE_CURVE's same_sense.
    let mut edge_ids: Vec<Option<usize>> = vec![None; brep.edges.len()];
    for &index in &used.edges {
        let edge = &brep.edges[index];
        let start = vertex_ids[edge.v0.index()];
        let end = vertex_ids[edge.v1.index()];
        let (Some(start), Some(end), Some(curve)) = (start, end, geometry_ids[index]) else {
            return Err(invalid("edge", index, "edge entity was not emitted"));
        };
        let id = entities.push(format!(
            "EDGE_CURVE('',#{start},#{end},#{curve},{})",
            fmt_bool(edge.t1 > edge.t0)
        ));
        edge_ids[index] = Some(id);
    }

    // Coedges as oriented edges: sense true traverses the edge v0 to v1,
    // which is the EDGE_CURVE direction, hence orientation = sense.
    let mut coedge_ids: Vec<Option<usize>> = vec![None; brep.coedges.len()];
    for &index in &used.coedges {
        let coedge = &brep.coedges[index];
        let Some(edge) = edge_ids[coedge.edge.index()] else {
            return Err(invalid("coedge", index, "edge entity was not emitted"));
        };
        let id = entities.push(format!(
            "ORIENTED_EDGE('',*,*,#{edge},{})",
            fmt_bool(coedge.sense)
        ));
        coedge_ids[index] = Some(id);
    }

    // Loops.
    let mut loop_ids: Vec<Option<usize>> = vec![None; brep.loops.len()];
    for &index in &used.loops {
        let mut oriented = Vec::with_capacity(brep.loops[index].coedges.len());
        for coedge in &brep.loops[index].coedges {
            let Some(id) = coedge_ids[coedge.index()] else {
                return Err(invalid("loop", index, "coedge entity was not emitted"));
            };
            oriented.push(id);
        }
        let id = entities.push(format!("EDGE_LOOP('',({}))", fmt_refs(&oriented)));
        loop_ids[index] = Some(id);
    }

    // Faces. The first loop of a face is its outer boundary. Bound
    // orientation is always `.T.`: loops are listed already following the
    // face-bound convention (CCW about the effective face normal for the
    // outer loop, CW for holes), which is what the orientation flag
    // asserts. (Emitting `same_sense` here instead misleads readers that
    // reverse `.F.` bounds — verified against OCCT.)
    let mut face_ids: Vec<Option<usize>> = vec![None; brep.faces.len()];
    for &index in &used.faces {
        let face = &brep.faces[index];
        let Some(surface) = surface_ids[face.surface.index()] else {
            return Err(invalid("face", index, "surface entity was not emitted"));
        };
        let mut bounds = Vec::with_capacity(face.loops.len());
        for (position, loop_id) in face.loops.iter().enumerate() {
            let Some(loop_ref) = loop_ids[loop_id.index()] else {
                return Err(invalid("face", index, "loop entity was not emitted"));
            };
            let kind = if position == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            bounds.push(entities.push(format!("{kind}('',#{loop_ref},.T.)")));
        }
        let id = entities.push(format!(
            "ADVANCED_FACE('',({}),#{surface},{})",
            fmt_refs(&bounds),
            fmt_bool(face.same_sense)
        ));
        face_ids[index] = Some(id);
    }

    // Shells and solids, one MANIFOLD_SOLID_BREP per shell.
    let mut solid_ids = Vec::with_capacity(brep.shells.len());
    for (shell_index, shell) in brep.shells.iter().enumerate() {
        let mut faces = Vec::with_capacity(shell.faces.len());
        for face in &shell.faces {
            let Some(id) = face_ids[face.index()] else {
                return Err(invalid("shell", shell_index, "face entity was not emitted"));
            };
            faces.push(id);
        }
        // Deterministic product/solid name in shell (append) order; the
        // shell and the solid wrapping it carry the same name.
        let name = fmt_step_string(&solid_names[shell_index]);
        let closed_shell = entities.push(format!("CLOSED_SHELL({name},({}))", fmt_refs(&faces)));
        solid_ids.push(entities.push(format!("MANIFOLD_SOLID_BREP({name},#{closed_shell})")));
    }

    // Optional per-solid colour styling, mirroring the chain OCCT's
    // STEPCAF writer emits per coloured label (verified against OCP):
    // one colour entity shared by a SURFACE_STYLE_USAGE(-> ... ->
    // FILL_AREA_STYLE_COLOUR) chain and a CURVE_STYLE, combined in a
    // PRESENTATION_STYLE_ASSIGNMENT under a STYLED_ITEM('color', ...)
    // referencing the solid. The styled items are linked into
    // presentation representations below (after the context exists).
    let mut styled_ids: Vec<usize> = Vec::new();
    if let Some(colours) = colours {
        for (shell_index, colour) in colours.iter().enumerate() {
            if let Some(colour) = colour {
                let colour_id = match predefined_colour_name(*colour) {
                    Some(name) => entities.push(format!("DRAUGHTING_PRE_DEFINED_COLOUR('{name}')")),
                    None => entities.push(format!(
                        "COLOUR_RGB('',{},{},{})",
                        fmt_real(linear_to_srgb(colour.0)),
                        fmt_real(linear_to_srgb(colour.1)),
                        fmt_real(linear_to_srgb(colour.2))
                    )),
                };
                let fill_colour = entities.push(format!("FILL_AREA_STYLE_COLOUR('',#{colour_id})"));
                let fill_style = entities.push(format!("FILL_AREA_STYLE('',(#{fill_colour}))"));
                let fill_area = entities.push(format!("SURFACE_STYLE_FILL_AREA(#{fill_style})"));
                let side_style = entities.push(format!("SURFACE_SIDE_STYLE('',(#{fill_area}))"));
                let usage = entities.push(format!("SURFACE_STYLE_USAGE(.BOTH.,#{side_style})"));
                let font =
                    entities.push("DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous')".to_string());
                let curve_style = entities.push(format!(
                    "CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{colour_id})"
                ));
                let assignment = entities.push(format!(
                    "PRESENTATION_STYLE_ASSIGNMENT((#{usage},#{curve_style}))"
                ));
                styled_ids.push(entities.push(format!(
                    "STYLED_ITEM('color',(#{assignment}),#{})",
                    solid_ids[shell_index]
                )));
            }
        }
    }

    // Global placement, units and uncertainty context.
    let global_placement = entities.placement(Vec3::ZERO, Vec3::X, Vec3::Z, "global placement")?;
    let length_unit =
        entities.push("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI., .METRE.) )".to_string());
    let uncertainty = entities.push(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{length_unit},'DISTANCE_ACCURACY_VALUE','Maximum Tolerance')",
        fmt_real(tol.len)
    ));
    let plane_angle_unit =
        entities.push("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($, .RADIAN.) )".to_string());
    let solid_angle_unit =
        entities.push("( NAMED_UNIT(*) SI_UNIT($, .STERADIAN.) SOLID_ANGLE_UNIT() )".to_string());
    let context = entities.push(format!(
        "( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_MEASUREMENT((#{length_unit},#{plane_angle_unit},#{solid_angle_unit})) GLOBAL_UNCERTAINTY_ASSIGNED_MEASUREMENT((#{uncertainty})) REPRESENTATION_CONTEXT('Context #1', '3D Context with UNIT and UNCERTAINTY') )"
    ));

    // Shape representations: one carrying every solid for the default
    // single-product form, or one per solid (placement + solid, as OCCT
    // emits per label) for the multi-product form.
    let representations: Vec<usize> = if names.is_some() {
        solid_ids
            .iter()
            .map(|solid| {
                entities.push(format!(
                    "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{global_placement},#{solid}),#{context})"
                ))
            })
            .collect()
    } else {
        let mut items = solid_ids;
        items.push(global_placement);
        vec![entities.push(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{context})",
            fmt_refs(&items)
        ))]
    };

    // Link each styled item into its own presentation representation
    // sharing the geometric context, as OCCT's coloured AP214 export
    // does (one per coloured product); the solids themselves stay in
    // the shape representations above.
    for styled in &styled_ids {
        entities.push(format!(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#{styled}),#{context})"
        ));
    }

    // Product linkage: without a SHAPE_DEFINITION_REPRESENTATION tying a
    // representation to a PRODUCT, STEP readers (verified against OCCT)
    // find no root shape to transfer. The default form has one product
    // carrying every solid; the multi-product form has one product (and
    // representation linkage) per shell, with no assembly linkage
    // between them, mirroring OCCT's AsIs transfer of top-level labels.
    let application_context = entities.push(
        "APPLICATION_CONTEXT('core data for automotive mechanical design processes')".to_string(),
    );
    entities.push(format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{application_context})"
    ));
    let product_names: Vec<String> = if names.is_some() {
        solid_names
    } else {
        vec!["plumb 1".to_string()]
    };
    for (index, product_name) in product_names.iter().enumerate() {
        let product_context = entities.push(format!(
            "PRODUCT_CONTEXT('',#{application_context},'mechanical')"
        ));
        let quoted = fmt_step_string(product_name);
        let product = entities.push(format!(
            "PRODUCT({quoted},{quoted},'',(#{product_context}))"
        ));
        let formation = entities.push(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let definition_context = entities.push(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{application_context},'design')"
        ));
        let definition = entities.push(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{definition_context})"
        ));
        let definition_shape =
            entities.push(format!("PRODUCT_DEFINITION_SHAPE('','',#{definition})"));
        entities.push(format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{definition_shape},#{})",
            representations[index]
        ));
    }

    let mut text = String::with_capacity(entities.bodies.len() * 48 + 512);
    text.push_str("ISO-10303-21;\nHEADER;\n");
    text.push_str("FILE_DESCRIPTION(('Plumb STEP AP214 export'),'2;1');\n");
    text.push_str(
        "FILE_NAME('plumb','1970-01-01T00:00:00',(''),(''),'Plumb AP214 writer','Plumb','');\n",
    );
    text.push_str("FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n");
    for (i, body) in entities.bodies.iter().enumerate() {
        text.push_str(&format!("#{} = {};\n", i + 1, body));
    }
    text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");

    out.write_all(text.as_bytes())
        .and_then(|()| out.flush())
        .map_err(|e| StepError::Io {
            kind: e.kind(),
            message: e.to_string(),
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_geom::Ellipse;
    use plumb_math::{Quat, Transform, Vec3};
    use plumb_topo::{
        CoedgeId, CurveId, EdgeId, FaceId, LoopId, SurfaceId, VertexId, box_brep, cone_brep,
        cylinder_brep, sphere_brep, torus_brep, validate,
    };

    fn write(brep: &Brep) -> Result<String, StepError> {
        let mut out = Vec::new();
        write_step(brep, Tol::STANDARD, &mut out)?;
        Ok(String::from_utf8(out).unwrap())
    }

    fn write_with_colours(
        brep: &Brep,
        colours: &[Option<(f64, f64, f64)>],
    ) -> Result<String, StepError> {
        let mut out = Vec::new();
        write_step_with_colours(brep, Tol::STANDARD, colours, &mut out)?;
        Ok(String::from_utf8(out).unwrap())
    }

    /// A two-shell B-rep: a 10x20x30 box at the origin plus a translated
    /// 5x5x5 box, merged by appending the second box's arenas with every
    /// typed index offset into the combined B-rep.
    fn two_box_brep() -> Brep {
        let mut combined = box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap();
        let second =
            box_brep(Vec3::new(5.0, 5.0, 5.0))
                .unwrap()
                .transformed(Transform::from_parts(
                    Quat::IDENTITY,
                    Vec3::new(100.0, 0.0, 0.0),
                    1.0,
                ));
        let vertex_off = combined.vertices.len() as u32;
        let edge_off = combined.edges.len() as u32;
        let coedge_off = combined.coedges.len() as u32;
        let loop_off = combined.loops.len() as u32;
        let face_off = combined.faces.len() as u32;
        let surface_off = combined.surfaces.len() as u32;
        let curve_off = combined.curves.len() as u32;

        combined.vertices.extend(second.vertices.iter().copied());
        combined.surfaces.extend(second.surfaces.iter().cloned());
        combined.curves.extend(second.curves.iter().cloned());
        for edge in &second.edges {
            combined.edges.push(plumb_topo::Edge {
                curve: CurveId(edge.curve.0 + curve_off),
                v0: VertexId(edge.v0.0 + vertex_off),
                v1: VertexId(edge.v1.0 + vertex_off),
                ..*edge
            });
        }
        for coedge in &second.coedges {
            combined.coedges.push(plumb_topo::Coedge {
                edge: EdgeId(coedge.edge.0 + edge_off),
                next: CoedgeId(coedge.next.0 + coedge_off),
                prev: CoedgeId(coedge.prev.0 + coedge_off),
                partner: coedge.partner.map(|id| CoedgeId(id.0 + coedge_off)),
                ..*coedge
            });
        }
        for loop_ in &second.loops {
            combined.loops.push(plumb_topo::Loop {
                coedges: loop_
                    .coedges
                    .iter()
                    .map(|id| CoedgeId(id.0 + coedge_off))
                    .collect(),
            });
        }
        for face in &second.faces {
            combined.faces.push(plumb_topo::Face {
                surface: SurfaceId(face.surface.0 + surface_off),
                loops: face
                    .loops
                    .iter()
                    .map(|id| LoopId(id.0 + loop_off))
                    .collect(),
                ..*face
            });
        }
        for shell in &second.shells {
            combined.shells.push(plumb_topo::Shell {
                faces: shell
                    .faces
                    .iter()
                    .map(|id| FaceId(id.0 + face_off))
                    .collect(),
                ..*shell
            });
        }
        combined
    }

    /// Every `#id` referenced on the right-hand side of an entity must be
    /// defined, and definitions must be the contiguous range `1..=N`.
    fn assert_references_resolve(text: &str) {
        // First pass: the defined ids. Our emitter allocates in dependency
        // order, so references only ever point backwards, but the checker
        // does not rely on that (STEP allows forward references).
        let mut defined = BTreeSet::new();
        for line in text.lines() {
            let Some((id, _)) = line.strip_prefix('#').and_then(|rest| rest.split_once('=')) else {
                continue;
            };
            defined.insert(id.trim().parse::<usize>().unwrap());
        }
        let max = defined.iter().max().copied().unwrap_or(0);
        assert_eq!(defined.len(), max, "entity ids must be contiguous from 1");

        // Second pass: every reference on a right-hand side must resolve.
        // The '#1' inside the 'Context #1' string parses as a reference to
        // #1, which exists, so it does not disturb the check.
        for line in text.lines() {
            let Some(rhs) = line
                .strip_prefix('#')
                .and_then(|rest| rest.split_once('=').map(|(_, rhs)| rhs))
            else {
                continue;
            };
            let mut chars = rhs.chars().peekable();
            while let Some(c) = chars.next() {
                if c != '#' {
                    continue;
                }
                let mut digits = String::new();
                while matches!(chars.peek(), Some(d) if d.is_ascii_digit()) {
                    digits.push(chars.next().unwrap());
                }
                if digits.is_empty() {
                    continue;
                }
                let reference: usize = digits.parse().unwrap();
                assert!(
                    defined.contains(&reference),
                    "line {line:?} references undefined #{reference}"
                );
            }
        }
    }

    #[test]
    fn box_step_has_header_faces_shell_and_solid() {
        let brep = box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap();
        let text = write(&brep).unwrap();

        assert!(text.starts_with("ISO-10303-21;\nHEADER;\n"));
        assert!(text.contains("FILE_DESCRIPTION(('Plumb STEP AP214 export'),'2;1');"));
        assert!(text.contains("FILE_NAME('plumb',"));
        assert!(text.contains("FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));"));
        assert!(text.trim_end().ends_with("END-ISO-10303-21;"));

        assert_eq!(text.matches("ADVANCED_FACE(").count(), 6);
        assert_eq!(text.matches("FACE_OUTER_BOUND(").count(), 6);
        assert_eq!(text.matches("PLANE(").count(), 6);
        assert_eq!(text.matches("EDGE_CURVE(").count(), 12);
        // One SURFACE_CURVE per edge, one PCURVE per (edge, face) use:
        // 12 edges x 2 faces, exact for straight lines in uv.
        assert_eq!(text.matches("SURFACE_CURVE(").count(), 12, "{text}");
        assert_eq!(text.matches("SEAM_CURVE(").count(), 0, "{text}");
        assert_eq!(text.matches("PCURVE(").count(), 24, "{text}");
        assert_eq!(text.matches("DEFINITIONAL_REPRESENTATION(").count(), 24);
        assert_eq!(text.matches("B_SPLINE_CURVE_WITH_KNOTS(").count(), 24);
        assert_eq!(text.matches("VERTEX_POINT(").count(), 8);
        assert!(text.contains("CLOSED_SHELL("));
        assert!(text.contains("MANIFOLD_SOLID_BREP("));
        assert!(text.contains("CLOSED_SHELL('PlumbSolid1',"), "{text}");
        assert!(
            text.contains("MANIFOLD_SOLID_BREP('PlumbSolid1',"),
            "{text}"
        );
        assert!(text.contains("ADVANCED_BREP_SHAPE_REPRESENTATION("));
        assert!(text.contains("GLOBAL_UNCERTAINTY_ASSIGNED_MEASUREMENT"));
        assert!(text.contains("GLOBAL_UNIT_ASSIGNED_MEASUREMENT"));
        assert!(text.contains("SI_UNIT(.MILLI., .METRE.)"));
        assert!(text.contains("'DISTANCE_ACCURACY_VALUE'"));
        // The PRODUCT linkage is what makes STEP readers transfer a root.
        assert!(text.contains("SHAPE_DEFINITION_REPRESENTATION("));
        assert!(text.contains("PRODUCT_DEFINITION_SHAPE("));
        assert!(text.contains("APPLICATION_PROTOCOL_DEFINITION("));
        assert_references_resolve(&text);
    }

    #[test]
    fn cylinder_step_has_cylindrical_surface_and_circles() {
        let brep = cylinder_brep(2.0, 5.0).unwrap();
        let text = write(&brep).unwrap();

        assert_eq!(text.matches("ADVANCED_FACE(").count(), 3);
        assert_eq!(text.matches("CYLINDRICAL_SURFACE(").count(), 1);
        assert_eq!(text.matches("CIRCLE(").count(), 2);
        assert_eq!(text.matches("LINE(").count(), 1);
        // The two circular edges are SURFACE_CURVEs (cap + lateral
        // pcurves); the seam is a SEAM_CURVE with both period copies.
        assert_eq!(text.matches("SURFACE_CURVE(").count(), 2, "{text}");
        assert_eq!(text.matches("SEAM_CURVE(").count(), 1, "{text}");
        assert_eq!(text.matches("PCURVE(").count(), 6, "{text}");
        // Seam copies at u = 0 and u = 2*pi.
        assert!(text.contains("(0.0,0.0)"), "{text}");
        assert!(text.contains("(6.283185307179586,0.0)"), "{text}");
        assert!(text.contains("MANIFOLD_SOLID_BREP("));
        assert_references_resolve(&text);
    }

    #[test]
    fn cone_sphere_torus_surfaces_are_emitted() {
        let cone = write(&cone_brep(1.0, 2.0, 3.0).unwrap()).unwrap();
        assert_eq!(cone.matches("CONICAL_SURFACE(").count(), 1);
        assert_eq!(cone.matches("ADVANCED_FACE(").count(), 3);
        assert_eq!(cone.matches("SURFACE_CURVE(").count(), 2, "{cone}");
        assert_eq!(cone.matches("SEAM_CURVE(").count(), 1, "{cone}");
        assert_eq!(cone.matches("PCURVE(").count(), 6, "{cone}");
        assert_references_resolve(&cone);

        let sphere = write(&sphere_brep(2.0).unwrap()).unwrap();
        assert_eq!(sphere.matches("SPHERICAL_SURFACE(").count(), 1);
        assert_eq!(sphere.matches("ADVANCED_FACE(").count(), 8);
        // 12 edges; each is used by two octant faces on the shared sphere
        // surface, whose identical pcurves deduplicate to one each.
        assert_eq!(sphere.matches("SURFACE_CURVE(").count(), 12, "{sphere}");
        assert_eq!(sphere.matches("PCURVE(").count(), 12, "{sphere}");
        assert_references_resolve(&sphere);

        let torus = write(&torus_brep(3.0, 1.0).unwrap()).unwrap();
        assert_eq!(torus.matches("TOROIDAL_SURFACE(").count(), 1);
        assert_eq!(torus.matches("ADVANCED_FACE(").count(), 1);
        // Both edges are seams of the single face: base + shifted copy.
        assert_eq!(torus.matches("SEAM_CURVE(").count(), 2, "{torus}");
        assert_eq!(torus.matches("PCURVE(").count(), 4, "{torus}");
        assert_references_resolve(&torus);
    }

    #[test]
    fn ellipse_curve_is_emitted_as_ellipse_entity() {
        let mut brep = box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap();
        brep.curves[0] = CurveGeom::Ellipse(Ellipse::new(Vec3::ZERO, Vec3::Z, 3.0, 1.5).unwrap());
        let text = write(&brep).unwrap();
        assert_eq!(text.matches("ELLIPSE(").count(), 1, "{text}");
        // Semi-axes in STEP argument order (a along ref_direction, b along
        // the derived placement y-axis).
        assert!(text.contains(",3.0,1.5)"), "{text}");
        // The replaced ellipse does not lie on either face using its edge,
        // so that edge falls back to the bare master curve: 11 of the
        // box's 12 edges keep their SURFACE_CURVE.
        assert_eq!(text.matches("SURFACE_CURVE(").count(), 11, "{text}");
        assert_eq!(text.matches("PCURVE(").count(), 22, "{text}");
        assert_references_resolve(&text);
    }

    #[test]
    fn degenerate_ellipse_curve_is_rejected() {
        let mut brep = box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap();
        let mut ellipse = Ellipse::new(Vec3::ZERO, Vec3::Z, 3.0, 1.5).unwrap();
        ellipse.a = 0.0;
        brep.curves[0] = CurveGeom::Ellipse(ellipse);
        let err = write(&brep).unwrap_err();
        assert!(
            matches!(&err, StepError::Degenerate { entity } if entity.contains("Ellipse")),
            "{err:?}"
        );
    }

    #[test]
    fn empty_brep_is_rejected_without_output() {
        let mut out = Vec::new();
        let err = write_step(&Brep::default(), Tol::STANDARD, &mut out).unwrap_err();
        assert_eq!(err, StepError::Empty);
        assert!(out.is_empty());
    }

    #[test]
    fn invalid_tolerance_is_rejected_without_output() {
        let brep = box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap();
        let mut out = Vec::new();
        // numeric-const: deliberately invalid tolerance values under test
        let err = write_step(&brep, Tol::new(0.0, 0.0), &mut out).unwrap_err();
        assert!(matches!(err, StepError::InvalidTolerance { .. }), "{err:?}");
        assert!(out.is_empty());
    }

    #[test]
    fn two_solid_brep_names_each_solid_and_round_trips() {
        let brep = two_box_brep();
        assert_eq!(brep.shells.len(), 2);
        let expected = validate(&brep).unwrap().mass.volume;
        assert!(
            (expected - 6125.0).abs() / 6125.0 < 1e-9,
            "combined volume {expected} vs 6125"
        );

        let text = write(&brep).unwrap();
        assert_eq!(
            text.matches("MANIFOLD_SOLID_BREP('PlumbSolid").count(),
            2,
            "{text}"
        );
        assert!(
            text.contains("MANIFOLD_SOLID_BREP('PlumbSolid1',"),
            "{text}"
        );
        assert!(
            text.contains("MANIFOLD_SOLID_BREP('PlumbSolid2',"),
            "{text}"
        );
        assert!(text.contains("CLOSED_SHELL('PlumbSolid1',"), "{text}");
        assert!(text.contains("CLOSED_SHELL('PlumbSolid2',"), "{text}");
        // Names follow shell (append) order.
        let first = text.find("MANIFOLD_SOLID_BREP('PlumbSolid1',").unwrap();
        let second = text.find("MANIFOLD_SOLID_BREP('PlumbSolid2',").unwrap();
        assert!(first < second, "{text}");
        assert_references_resolve(&text);

        let imported = crate::step_read::read_step(&text, Tol::STANDARD).unwrap();
        assert_eq!(imported.shells.len(), 2);
        let validation = validate(&imported).unwrap();
        assert_eq!(validation.shells.len(), 2);
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "round-trip volume {} vs {expected}",
            validation.mass.volume
        );
    }

    /// The `#id` defined on the (single) line containing `needle`.
    fn line_id(text: &str, needle: &str) -> usize {
        let line = text
            .lines()
            .find(|line| line.contains(needle))
            .unwrap_or_else(|| panic!("no line containing {needle:?} in:\n{text}"));
        line.strip_prefix('#')
            .and_then(|rest| rest.split('=').next())
            .unwrap()
            .trim()
            .parse()
            .unwrap()
    }

    #[test]
    fn coloured_two_solid_styles_only_the_first_solid_and_round_trips() {
        let brep = two_box_brep();
        let red = Some((1.0, 0.0, 0.0));
        let text = write_with_colours(&brep, &[red, None]).unwrap();

        // Exact corner colour (1, 0, 0): OCCT names it, no COLOUR_RGB.
        assert_eq!(text.matches("COLOUR_RGB(").count(), 0, "{text}");
        assert_eq!(
            text.matches("DRAUGHTING_PRE_DEFINED_COLOUR('red')").count(),
            1,
            "{text}"
        );
        assert_eq!(
            text.matches("PRESENTATION_STYLE_ASSIGNMENT(").count(),
            1,
            "{text}"
        );
        assert_eq!(text.matches("STYLED_ITEM(").count(), 1, "{text}");
        assert_eq!(
            text.matches("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION(")
                .count(),
            1,
            "{text}"
        );
        // A coloured export uses one PRODUCT per shell (OCCT's
        // per-label structure), so each XCAF root label carries its
        // solid's colour.
        assert_eq!(text.matches("PRODUCT(").count(), 2, "{text}");
        assert!(
            text.contains("PRODUCT('PlumbSolid1','PlumbSolid1',''"),
            "{text}"
        );
        assert_eq!(
            text.matches("SHAPE_DEFINITION_REPRESENTATION(").count(),
            2,
            "{text}"
        );
        // The OCCT STEPCAF chain: surface usage -> ... -> fill-area
        // colour, plus a curve style, both sharing the one colour.
        for entity in [
            "SURFACE_STYLE_USAGE(.BOTH.,",
            "SURFACE_SIDE_STYLE('',(",
            "SURFACE_STYLE_FILL_AREA(",
            "FILL_AREA_STYLE('',(",
            "FILL_AREA_STYLE_COLOUR('',",
            "CURVE_STYLE('',",
            "DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous')",
            "POSITIVE_LENGTH_MEASURE(0.1)",
        ] {
            assert_eq!(text.matches(entity).count(), 1, "{entity} in:\n{text}");
        }

        let solid1 = line_id(&text, "MANIFOLD_SOLID_BREP('PlumbSolid1',");
        let solid2 = line_id(&text, "MANIFOLD_SOLID_BREP('PlumbSolid2',");
        let colour = line_id(&text, "DRAUGHTING_PRE_DEFINED_COLOUR('red')");
        let usage = line_id(&text, "SURFACE_STYLE_USAGE(");
        let curve_style = line_id(&text, "CURVE_STYLE(");
        let assignment = line_id(&text, "PRESENTATION_STYLE_ASSIGNMENT(");
        assert!(
            text.contains(&format!("FILL_AREA_STYLE_COLOUR('',#{colour})")),
            "{text}"
        );
        assert!(
            text.contains(&format!(
                "CURVE_STYLE('',#{},POSITIVE_LENGTH_MEASURE(0.1),#{colour})",
                line_id(&text, "DRAUGHTING_PRE_DEFINED_CURVE_FONT(")
            )),
            "{text}"
        );
        assert!(
            text.contains(&format!(
                "PRESENTATION_STYLE_ASSIGNMENT((#{usage},#{curve_style}))"
            )),
            "{text}"
        );
        assert!(
            text.contains(&format!("STYLED_ITEM('color',(#{assignment}),#{solid1})")),
            "{text}"
        );
        assert!(
            !text.contains(&format!("STYLED_ITEM('color',(#{assignment}),#{solid2})")),
            "{text}"
        );
        assert_references_resolve(&text);

        // Our reader ignores the styling entities and imports the solids.
        let imported = crate::step_read::read_step(&text, Tol::STANDARD).unwrap();
        assert_eq!(imported.shells.len(), 2);
        let validation = validate(&imported).unwrap();
        let expected = validate(&brep).unwrap().mass.volume;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "round-trip volume {} vs {expected}",
            validation.mass.volume
        );
    }

    #[test]
    fn arbitrary_colour_is_srgb_encoded_colour_rgb_in_fill_area_chain() {
        let brep = box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap();
        // linear (0.2, 0.4, 0.6) -> sRGB (0.4845..., 0.6651..., 0.7977...)
        let text = write_with_colours(&brep, &[Some((0.2, 0.4, 0.6))]).unwrap();
        assert_eq!(
            text.matches("DRAUGHTING_PRE_DEFINED_COLOUR(").count(),
            0,
            "{text}"
        );
        assert_eq!(text.matches("COLOUR_RGB(").count(), 1, "{text}");
        assert!(text.contains("COLOUR_RGB('',0.4845292"), "{text}");
        assert!(text.contains(",0.66518508"), "{text}");
        assert!(text.contains(",0.7977377"), "{text}");
        assert!(text.contains("FILL_AREA_STYLE_COLOUR('',"), "{text}");
        assert_references_resolve(&text);

        // The eight corner colours are the only named ones.
        for (colour, name) in [
            ((1.0, 0.0, 0.0), "red"),
            ((0.0, 1.0, 0.0), "green"),
            ((0.0, 0.0, 1.0), "blue"),
            ((1.0, 1.0, 0.0), "yellow"),
            ((1.0, 0.0, 1.0), "magenta"),
            ((0.0, 1.0, 1.0), "cyan"),
            ((0.0, 0.0, 0.0), "black"),
            ((1.0, 1.0, 1.0), "white"),
        ] {
            assert_eq!(predefined_colour_name(colour), Some(name), "{colour:?}");
        }
        assert_eq!(predefined_colour_name((0.5, 0.5, 0.5)), None);
        assert_eq!(linear_to_srgb(0.0), 0.0);
        assert!((linear_to_srgb(1.0) - 1.0).abs() < 1e-12); // numeric-const: sRGB(1) == 1 up to rounding
    }

    #[test]
    fn named_coloured_combines_names_and_colours() {
        let brep = two_box_brep();
        let names = vec!["Alpha".to_string(), String::new()];
        let colours = [Some((1.0, 0.0, 0.0)), None];
        let mut out = Vec::new();
        write_step_named_coloured(&brep, Tol::STANDARD, &names, &colours, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(text.contains("PRODUCT('Alpha','Alpha',''"), "{text}");
        assert!(
            text.contains("PRODUCT('PlumbSolid2','PlumbSolid2',''"),
            "{text}"
        );
        assert_eq!(text.matches("STYLED_ITEM(").count(), 1, "{text}");
        assert_references_resolve(&text);
        let imported = crate::step_read::read_step(&text, Tol::STANDARD).unwrap();
        assert_eq!(imported.shells.len(), 2);
    }

    #[test]
    fn multi_product_emits_one_product_and_representation_per_shell() {
        let brep = two_box_brep();
        let names = vec!["Alpha".to_string(), "Beta's".to_string()];
        let mut out = Vec::new();
        write_step_multi_product(&brep, Tol::STANDARD, &names, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(text.matches("PRODUCT(").count(), 2, "{text}");
        assert!(text.contains("PRODUCT('Alpha','Alpha',''"), "{text}");
        // Apostrophe doubled per STEP string rules.
        assert!(text.contains("PRODUCT('Beta''s','Beta''s',''"), "{text}");
        assert_eq!(
            text.matches("ADVANCED_BREP_SHAPE_REPRESENTATION(").count(),
            2,
            "{text}"
        );
        assert_eq!(
            text.matches("SHAPE_DEFINITION_REPRESENTATION(").count(),
            2,
            "{text}"
        );
        assert_references_resolve(&text);

        let imported = crate::step_read::read_step(&text, Tol::STANDARD).unwrap();
        assert_eq!(imported.shells.len(), 2);
        let expected = validate(&brep).unwrap().mass.volume;
        let actual = validate(&imported).unwrap().mass.volume;
        assert!(
            (actual - expected).abs() / expected < 1e-9,
            "{actual} vs {expected}"
        ); // numeric-const: round-trip volume gate

        // Empty slice: defaults, matching the solid names.
        let mut out = Vec::new();
        write_step_multi_product(&brep, Tol::STANDARD, &[], &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(
            text.contains("PRODUCT('PlumbSolid1','PlumbSolid1',''"),
            "{text}"
        );
        assert!(
            text.contains("PRODUCT('PlumbSolid2','PlumbSolid2',''"),
            "{text}"
        );
        assert_references_resolve(&text);

        // Wrong count: rejected, nothing written.
        let mut out = Vec::new();
        let err = write_step_multi_product(&brep, Tol::STANDARD, &["only".to_string()], &mut out)
            .unwrap_err();
        assert_eq!(
            err,
            StepError::NameCountMismatch {
                expected: 2,
                actual: 1
            }
        );
        assert!(out.is_empty());
    }

    #[test]
    fn default_and_all_none_writes_have_no_styling_entities() {
        let brep = two_box_brep();
        let text = write(&brep).unwrap();
        for styled in [
            "COLOUR_RGB(",
            "DRAUGHTING_PRE_DEFINED_COLOUR(",
            "PRESENTATION_STYLE_ASSIGNMENT(",
            "SURFACE_STYLE_USAGE(",
            "FILL_AREA_STYLE_COLOUR(",
            "CURVE_STYLE(",
            "STYLED_ITEM(",
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION(",
        ] {
            assert!(
                !text.contains(styled),
                "{styled} in default output:\n{text}"
            );
        }
        assert_eq!(write_with_colours(&brep, &[None, None]).unwrap(), text);
    }

    #[test]
    fn invalid_colour_components_are_rejected_without_output() {
        let brep = box_brep(Vec3::new(10.0, 20.0, 30.0)).unwrap();
        // Colour components are data under test, not tolerances.
        let cases: [[f64; 3]; 4] = [
            [1.5, 0.0, 0.0],
            [0.0, -0.25, 0.0],
            [0.0, 0.0, f64::NAN],
            [0.0, f64::INFINITY, 0.0],
        ];
        for [red, green, blue] in cases {
            let mut out = Vec::new();
            let err = write_step_with_colours(
                &brep,
                Tol::STANDARD,
                &[Some((red, green, blue))],
                &mut out,
            )
            .unwrap_err();
            assert!(
                matches!(err, StepError::InvalidColour { shell: 0, .. }),
                "colour ({red:?}, {green:?}, {blue:?}): {err:?}"
            );
            assert!(out.is_empty());
        }
    }

    #[test]
    fn colour_count_mismatch_is_rejected_without_output() {
        let brep = two_box_brep();
        let mut out = Vec::new();
        let err = write_step_with_colours(&brep, Tol::STANDARD, &[Some((1.0, 0.0, 0.0))], &mut out)
            .unwrap_err();
        assert_eq!(
            err,
            StepError::ColourCountMismatch {
                expected: 2,
                actual: 1
            }
        );
        assert!(out.is_empty());

        let mut out = Vec::new();
        let err = write_step_with_colours(&brep, Tol::STANDARD, &[None, None, None], &mut out)
            .unwrap_err();
        assert_eq!(
            err,
            StepError::ColourCountMismatch {
                expected: 2,
                actual: 3
            }
        );
        assert!(out.is_empty());
    }

    #[test]
    fn step_string_escapes_apostrophes_and_backslashes() {
        assert_eq!(fmt_step_string(""), "''");
        assert_eq!(fmt_step_string("PlumbSolid1"), "'PlumbSolid1'");
        // ISO 10303-21: `'` -> `''` and `\` -> `\\` inside the literal.
        assert_eq!(fmt_step_string("a'b\\c"), "'a''b\\\\c'");
        assert_eq!(fmt_step_string("'\\"), "'''\\\\'");
    }

    #[test]
    fn plane_cap_pcurve_samples_meet_the_sagitta_bound() {
        use plumb_geom::Surface as _;
        let brep = cylinder_brep(2.0, 5.0).unwrap();
        // Find a (circle edge, plane face) pair whose fitted pcurve has
        // many samples (a cap circle, curved in uv).
        let mut found = None;
        for (face_index, face) in brep.faces.iter().enumerate() {
            let surface = &brep.surfaces[face.surface.index()];
            if !matches!(surface, SurfaceGeom::Plane(_)) {
                continue;
            }
            for loop_id in &face.loops {
                for coedge_id in &brep.loops[loop_id.index()].coedges {
                    let edge_index = brep.coedges[coedge_id.index()].edge.index();
                    if let Some(samples) =
                        compute_pcurve_samples(&brep, edge_index, face_index, Tol::STANDARD)
                    {
                        if samples.len() > 100 {
                            found = Some((edge_index, face_index, samples));
                        }
                    }
                }
            }
        }
        let (edge_index, face_index, samples) = found.expect("a curved cap pcurve");
        let _ = edge_index;
        let surface = &brep.surfaces[brep.faces[face_index].surface.index()];
        let curve = &brep.curves[brep.edges[edge_index].curve.index()];
        let (center, radius) = match curve {
            CurveGeom::Circle(circle) => (circle.center, circle.radius),
            _ => unreachable!("search selected a circle edge"),
        };
        let center_uv = surface.invert(center).unwrap();
        let bound = Tol::STANDARD.len / 4.0;
        for window in samples.windows(2) {
            let (a, b) = (&window[0].uv, &window[1].uv);
            // Samples lie on the cap circle in uv.
            for uv in [a, b] {
                let radial = (*uv - center_uv).length();
                assert!(
                    (radial - radius).abs() < 1e-9,
                    "sample {uv:?} radial {radial}"
                );
            }
            let chord_mid = a.lerp(*b, 0.5);
            let sagitta = radius - (chord_mid - center_uv).length();
            assert!(
                sagitta <= bound * 1.000_001 + 1e-12,
                "sagitta {sagitta} > {bound}"
            );
            assert!(sagitta >= 0.0, "chord outside circle: {sagitta}");
        }
    }

    #[test]
    fn pcurved_cylinder_round_trips_through_our_reader() {
        let brep = cylinder_brep(2.0, 5.0).unwrap();
        let text = write(&brep).unwrap();
        assert!(text.contains("SURFACE_CURVE("), "{text}");
        assert!(text.contains("SEAM_CURVE("), "{text}");
        let imported = crate::step_read::read_step(&text, Tol::STANDARD).unwrap();
        let validation = validate(&imported).unwrap();
        let expected = validate(&brep).unwrap().mass.volume;
        assert!(
            (validation.mass.volume - expected).abs() / expected < 1e-9,
            "round-trip volume {} vs {expected}",
            validation.mass.volume
        );
    }

    #[test]
    fn numbers_are_step_reals_with_decimal_points() {
        assert_eq!(fmt_real(0.0), "0.0");
        assert_eq!(fmt_real(-0.0), "0.0");
        assert_eq!(fmt_real(1.0), "1.0");
        assert_eq!(fmt_real(-2.5), "-2.5");
        assert_eq!(fmt_real(0.000001), "0.000001");
    }
}
