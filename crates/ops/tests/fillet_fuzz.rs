//! Deterministic seeded fuzz/hardening sweep for `fillet_edge` and
//! `chamfer_edge` (Phase 6 hardening): panic-freedom and no invalid `Ok`
//! results.
//!
//! Generates random boxes, cylinders (rim edges) and extruded prisms
//! (triangular wedges, convex quad prisms, L- and U-channel prisms with
//! reflex edges, and oblique `sweep_wire` prisms whose end caps are
//! slanted to the swept edges) — kinds stratified by a weighted cycle
//! over the solid index (`KIND_CYCLE`) so rim and reflex coverage is
//! guaranteed in every run, with all dimensions drawn from the seeded
//! stream — randomly rotates about half of them, then
//! for every solid iterates *all* of its edges deterministically in index
//! order. For each edge it draws sweep parameters log-uniformly in
//! `[0.01, 3] x feature_size` (feature size = the solid's shortest edge,
//! or `min(r, h)` for a cylinder) so both valid and invalid sizes are
//! covered, and runs both `fillet_edge` (one radius) and `chamfer_edge`
//! (two distances). A "case" is one such edge attempt on one solid (both
//! operations run on it): solids are generated one at a time and each is
//! iterated in full, stopping once at least `PLUMB_FILLET_FUZZ_COUNT`
//! attempts have run, so the attempt count overshoots the target by less
//! than one solid's edge count.
//!
//! Assertions per attempt (a panic anywhere fails the test outright and
//! the case line is printed before the attempts, naming a repro):
//!
//! * `Ok` result passes `plumb_topo::validate`, and `mass_properties`
//!   yields a finite positive volume;
//! * volume direction, when the edge is classifiable (see
//!   [`classify_edge`] — the same step-sign test the fillet uses): a
//!   convex fillet and any successful chamfer remove volume
//!   (`result < original`), a reflex (concave) fillet round adds volume
//!   (`result > original`), each with a relative tolerance slack.
//! * Unclassifiable edges (flat / mixed signs, or not exactly two planar
//!   adjacent faces) skip only the direction check.
//!
//! `Err` from either operation is acceptable for any reason and is counted
//! per error variant in the summary histogram. Nothing here expects a
//! particular parameter to succeed.
//!
//! Deterministic by default. Overrides: `PLUMB_FILLET_FUZZ_COUNT` (target
//! number of edge attempts, default [`DEFAULT_COUNT`]; every edge of every
//! started solid is tried) and `PLUMB_FILLET_FUZZ_SEED` (u64, default
//! [`DEFAULT_SEED`]). Run with `--nocapture` for per-case lines, the
//! histograms and the elapsed time. The default is sized to finish in
//! about two minutes in release at `Tol::STANDARD` (a single fillet plus
//! its validate/mass checks costs roughly half a second there); raise the
//! count for a deeper sweep.

use std::collections::BTreeMap;
use std::fmt;
use std::time::Instant;

use plumb_math::{Quat, Tol, Transform, Vec2, Vec3};
use plumb_ops::{ChamferError, FilletError};
use plumb_ops::{chamfer_edge, extrude_wire, fillet_edge, sweep_wire};
use plumb_topo::{Brep, EdgeId, box_brep, cylinder_brep, mass_properties, validate};

const DEFAULT_SEED: u64 = 0xF111_37F0_5EED_2026;
const DEFAULT_COUNT: usize = 200;
/// Slack for the volume-direction checks, relative to the original volume.
/// Volume changes for the smallest radii in the sweep (~0.01 x feature)
/// can be ~1e-5 of the solid volume, and the sampled conic trims of
/// slanted-end fillets limit absolute accuracy, so the direction is only
/// asserted beyond this slack.
const DIR_REL_TOL: f64 = 1e-6; // numeric-const: volume-direction relative slack

// ---------------------------------------------------------------------------
// splitmix64 PRNG (no external crates, same generator as boolean_fuzz).
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct Splitmix64 {
    state: u64,
}

impl Splitmix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in `[0, 1)`.
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }

    /// Log-uniform in `[0.5, 5]`.
    fn log_dim(&mut self) -> f64 {
        (0.5f64.ln() + (5.0f64.ln() - 0.5f64.ln()) * self.next_f64()).exp()
    }

    /// Log-uniform multiplier in `[0.01, 3]`.
    fn log_factor(&mut self) -> f64 {
        (0.01f64.ln() + (3.0f64.ln() - 0.01f64.ln()) * self.next_f64()).exp()
    }

    fn below(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

fn random_unit_axis(rng: &mut Splitmix64) -> Vec3 {
    loop {
        let candidate = Vec3::new(
            rng.range(-1.0, 1.0),
            rng.range(-1.0, 1.0),
            rng.range(-1.0, 1.0),
        );
        let len_sq = candidate.length_squared();
        if (0.1..=1.0).contains(&len_sq) {
            return candidate / len_sq.sqrt();
        }
    }
}

// ---------------------------------------------------------------------------
// Solid generation.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Box,
    Cylinder,
    TriangleWedge,
    QuadPrism,
    LPrism,
    UPrism,
    ObliquePrism,
}

impl Kind {
    fn name(self) -> &'static str {
        match self {
            Kind::Box => "box",
            Kind::Cylinder => "cylinder",
            Kind::TriangleWedge => "wedge",
            Kind::QuadPrism => "quad-prism",
            Kind::LPrism => "l-prism",
            Kind::UPrism => "u-prism",
            Kind::ObliquePrism => "oblique-prism",
        }
    }
}

/// One generated solid, described so a failure line is a complete repro:
/// rebuild from `spec` (drawn from the seeded stream at `index`) and apply
/// `edge` with its parameter to reproduce.
#[derive(Clone, Debug)]
struct SolidSpec {
    kind: Kind,
    /// Box dimensions, or profile-defining parameters (see `describe`).
    dims: [f64; 4],
    profile: Vec<Vec2>,
    depth: f64,
    /// For oblique prisms: the full sweep displacement.
    displacement: Vec3,
    rotate: bool,
    axis: Vec3,
    angle: f64,
    translation: Vec3,
}

impl fmt::Display for SolidSpec {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}(dims={:?} profile={:?} depth={:?} disp=({:?},{:?},{:?}) rotate={} axis=({:?},{:?},{:?}) angle={:?} t=({:?},{:?},{:?}))",
            self.kind.name(),
            self.dims,
            self.profile,
            self.depth,
            self.displacement.x,
            self.displacement.y,
            self.displacement.z,
            self.rotate,
            self.axis.x,
            self.axis.y,
            self.axis.z,
            self.angle,
            self.translation.x,
            self.translation.y,
            self.translation.z,
        )
    }
}

/// A simple CCW convex-ish profile polygon from the seeded stream.
/// `choice`: 0 triangle wedge, 1 convex quad (trapezoid), 2 L (one reflex
/// vertex), 3 U-channel (two reflex vertices).
fn gen_profile(rng: &mut Splitmix64, choice: u64) -> (Vec<Vec2>, Kind) {
    let w = rng.log_dim();
    let h = rng.log_dim();
    match choice {
        0 => {
            let apex_x = w * rng.range(0.2, 0.8);
            (
                vec![Vec2::new(0.0, 0.0), Vec2::new(w, 0.0), Vec2::new(apex_x, h)],
                Kind::TriangleWedge,
            )
        }
        1 => {
            let cut_left = w * rng.range(0.0, 0.35);
            let cut_right = w * rng.range(0.0, 0.35);
            (
                vec![
                    Vec2::new(0.0, 0.0),
                    Vec2::new(w, 0.0),
                    Vec2::new(w - cut_right, h),
                    Vec2::new(cut_left, h),
                ],
                Kind::QuadPrism,
            )
        }
        3 => {
            let x1 = w * rng.range(0.2, 0.4);
            let x2 = w * rng.range(0.6, 0.8);
            let y0 = h * rng.range(0.3, 0.7);
            (
                vec![
                    Vec2::new(0.0, 0.0),
                    Vec2::new(w, 0.0),
                    Vec2::new(w, h),
                    Vec2::new(x2, h),
                    Vec2::new(x2, y0),
                    Vec2::new(x1, y0),
                    Vec2::new(x1, h),
                    Vec2::new(0.0, h),
                ],
                Kind::UPrism,
            )
        }
        _ => {
            let nx = w * rng.range(0.3, 0.7);
            let ny = h * rng.range(0.3, 0.7);
            (
                vec![
                    Vec2::new(0.0, 0.0),
                    Vec2::new(w, 0.0),
                    Vec2::new(w, ny),
                    Vec2::new(nx, ny),
                    Vec2::new(nx, h),
                    Vec2::new(0.0, h),
                ],
                Kind::LPrism,
            )
        }
    }
}

/// Weighted kind cycle (20 solids: 4 box, 2 cylinder, 3 wedge, 3 quad,
/// 4 L, 2 U, 2 oblique), indexed by solid number. Stratifying the kind
/// choice — instead of drawing it from the seeded stream — guarantees
/// every run covers cylinders (rim edges) and L/U prisms (reflex edges)
/// even in its first few solids; the seeded stream still drives every
/// dimension, profile, transform and sweep parameter.
const KIND_CYCLE: [Kind; 20] = [
    Kind::Box,
    Kind::LPrism,
    Kind::Cylinder,
    Kind::TriangleWedge,
    Kind::UPrism,
    Kind::QuadPrism,
    Kind::ObliquePrism,
    Kind::Box,
    Kind::LPrism,
    Kind::TriangleWedge,
    Kind::Cylinder,
    Kind::QuadPrism,
    Kind::UPrism,
    Kind::ObliquePrism,
    Kind::Box,
    Kind::LPrism,
    Kind::TriangleWedge,
    Kind::QuadPrism,
    Kind::LPrism,
    Kind::Box,
];

fn gen_solid(rng: &mut Splitmix64, solid_index: usize) -> SolidSpec {
    let kind = KIND_CYCLE[solid_index % KIND_CYCLE.len()];
    let (profile, depth, displacement, dims): (Vec<Vec2>, f64, Vec3, [f64; 4]) = match kind {
        Kind::Box => {
            let d = [rng.log_dim(), rng.log_dim(), rng.log_dim(), 0.0];
            (Vec::new(), d[2], Vec3::new(0.0, 0.0, d[2]), d)
        }
        Kind::Cylinder => {
            // dims = (radius, height): rim edges exercise the torus/cone
            // rim paths; the seam edge exercises their rejection.
            let d = [rng.range(0.5, 2.0), rng.log_dim(), 0.0, 0.0];
            (Vec::new(), d[1], Vec3::new(0.0, 0.0, d[1]), d)
        }
        Kind::ObliquePrism => {
            // Profile sub-choice reuses the wedge/quad/L/U shapes.
            let choice = rng.below(4);
            let (profile, _) = gen_profile(rng, choice);
            let depth = rng.log_dim();
            let displacement = Vec3::new(
                depth * rng.range(-0.7, 0.7),
                depth * rng.range(-0.7, 0.7),
                depth,
            );
            (profile, depth, displacement, [0.0; 4])
        }
        Kind::TriangleWedge => {
            let (profile, _) = gen_profile(rng, 0);
            let depth = rng.log_dim();
            (profile.clone(), depth, Vec3::new(0.0, 0.0, depth), [0.0; 4])
        }
        Kind::QuadPrism => {
            let (profile, _) = gen_profile(rng, 1);
            let depth = rng.log_dim();
            (profile.clone(), depth, Vec3::new(0.0, 0.0, depth), [0.0; 4])
        }
        Kind::LPrism => {
            let (profile, _) = gen_profile(rng, 2);
            let depth = rng.log_dim();
            (profile.clone(), depth, Vec3::new(0.0, 0.0, depth), [0.0; 4])
        }
        Kind::UPrism => {
            let (profile, _) = gen_profile(rng, 3);
            let depth = rng.log_dim();
            (profile.clone(), depth, Vec3::new(0.0, 0.0, depth), [0.0; 4])
        }
    };
    let rotate = rng.next_f64() < 0.5;
    SolidSpec {
        kind,
        dims,
        profile,
        depth,
        displacement,
        rotate,
        axis: random_unit_axis(rng),
        angle: rng.range(0.0, std::f64::consts::TAU),
        translation: Vec3::new(
            rng.range(-2.0, 2.0),
            rng.range(-2.0, 2.0),
            rng.range(-2.0, 2.0),
        ),
    }
}

fn build_solid(spec: &SolidSpec, tol: Tol) -> Result<Brep, String> {
    let brep = match spec.kind {
        Kind::Box => box_brep(Vec3::new(spec.dims[0], spec.dims[1], spec.dims[2]))
            .map_err(|e| format!("box_brep: {e}"))?,
        Kind::Cylinder => {
            cylinder_brep(spec.dims[0], spec.dims[1]).map_err(|e| format!("cylinder_brep: {e}"))?
        }
        Kind::ObliquePrism => sweep_wire(
            &spec.profile,
            Vec3::ZERO,
            Vec3::X,
            Vec3::Y,
            spec.displacement,
            tol,
        )
        .map_err(|e| format!("sweep_wire: {e}"))?,
        _ => extrude_wire(&spec.profile, spec.depth, tol)
            .map_err(|e| format!("extrude_wire: {e}"))?,
    };
    Ok(if spec.rotate {
        brep.transformed(Transform::from_parts(
            Quat::from_axis_angle(spec.axis, spec.angle),
            spec.translation,
            1.0,
        ))
    } else {
        brep
    })
}

// ---------------------------------------------------------------------------
// Edge classification (convex / reflex / unknown) for volume direction.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EdgeClass {
    Convex,
    Reflex,
    Unknown,
}

impl EdgeClass {
    fn name(self) -> &'static str {
        match self {
            EdgeClass::Convex => "convex",
            EdgeClass::Reflex => "reflex",
            EdgeClass::Unknown => "unknown",
        }
    }
}

/// Classify an edge by replicating the fillet's step-sign test: for each
/// adjacent face, step from the edge into the face (loop-traversal inward
/// direction) and dot with the other face's outward normal. Both negative
/// is convex, both positive is reflex, anything else (flat, mixed, not
/// exactly two planar adjacent faces, degenerate) is unknown and only the
/// direction check is skipped.
fn classify_edge(brep: &Brep, edge_id: EdgeId, tol: Tol) -> EdgeClass {
    let Some(edge) = brep.edge(edge_id) else {
        return EdgeClass::Unknown;
    };
    let (Some(v0), Some(v1)) = (brep.vertex(edge.v0), brep.vertex(edge.v1)) else {
        return EdgeClass::Unknown;
    };
    let Some(axis) = (v1.point - v0.point).normalized() else {
        return EdgeClass::Unknown;
    };
    // (outward normal, traversal direction) per adjacent face, face order.
    // Only adjacent faces must be planar (a rim edge of a cylinder has a
    // cylindrical neighbour and stays Unknown); other faces are ignored.
    let mut faces: Vec<(Vec3, Vec3)> = Vec::new();
    for face in &brep.faces {
        let mut traversal: Option<Vec3> = None;
        for &loop_id in &face.loops {
            let Some(loop_) = brep.loop_(loop_id) else {
                return EdgeClass::Unknown;
            };
            for &coedge_id in &loop_.coedges {
                let Some(coedge) = brep.coedge(coedge_id) else {
                    return EdgeClass::Unknown;
                };
                if coedge.edge == edge_id {
                    traversal = Some(if coedge.sense { axis } else { -axis });
                }
            }
        }
        let Some(traversal) = traversal else {
            continue;
        };
        let Some(surface) = brep.surface(face.surface) else {
            return EdgeClass::Unknown;
        };
        let Some(plane) = surface.as_plane() else {
            return EdgeClass::Unknown;
        };
        let normal = if face.same_sense {
            plane.normal()
        } else {
            -plane.normal()
        };
        faces.push((normal, traversal));
    }
    if faces.len() != 2 {
        return EdgeClass::Unknown;
    }
    let inward =
        |normal: Vec3, traversal: Vec3| -> Option<Vec3> { normal.cross(traversal).normalized() };
    let (Some(in1), Some(in2)) = (
        inward(faces[0].0, faces[0].1),
        inward(faces[1].0, faces[1].1),
    ) else {
        return EdgeClass::Unknown;
    };
    let step1 = in1.dot(faces[1].0);
    let step2 = in2.dot(faces[0].0);
    if step1.abs() <= tol.ang || step2.abs() <= tol.ang {
        return EdgeClass::Unknown;
    }
    match (step1 < 0.0, step2 < 0.0) {
        (true, true) => EdgeClass::Convex,
        (false, false) => EdgeClass::Reflex,
        _ => EdgeClass::Unknown,
    }
}

fn fillet_variant(error: &FilletError) -> &'static str {
    match error {
        FilletError::DanglingReference => "DanglingReference",
        FilletError::NonPlanarFace { .. } => "NonPlanarFace",
        FilletError::DegenerateEdge => "DegenerateEdge",
        FilletError::NonStraightEdge => "NonStraightEdge",
        FilletError::NonConvex => "NonConvex",
        FilletError::InvalidRadius { .. } => "InvalidRadius",
        FilletError::RadiusTooLarge { .. } => "RadiusTooLarge",
        FilletError::MultiLoopFace { .. } => "MultiLoopFace",
        FilletError::InvalidResult(_) => "InvalidResult",
    }
}

fn chamfer_variant(error: &ChamferError) -> &'static str {
    match error {
        ChamferError::DanglingReference => "DanglingReference",
        ChamferError::NonPlanarFace { .. } => "NonPlanarFace",
        ChamferError::NonConvex => "NonConvex",
        ChamferError::DegenerateEdge => "DegenerateEdge",
        ChamferError::InvalidDistance { .. } => "InvalidDistance",
        ChamferError::RadiusTooLarge { .. } => "RadiusTooLarge",
        ChamferError::MultiLoopFace { .. } => "MultiLoopFace",
        ChamferError::InvalidResult(_) => "InvalidResult",
    }
}

// ---------------------------------------------------------------------------
// The sweep.
// ---------------------------------------------------------------------------

#[test]
fn fillet_chamfer_fuzz_panic_freedom_and_no_invalid_ok() {
    let seed: u64 = std::env::var("PLUMB_FILLET_FUZZ_SEED")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(DEFAULT_SEED);
    let count: usize = std::env::var("PLUMB_FILLET_FUZZ_COUNT")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(DEFAULT_COUNT);
    let tol = Tol::STANDARD;
    eprintln!(
        "fillet_fuzz: seed={seed} count={count} (edge attempts; all edges of each started solid x fillet+chamfer)"
    );

    let mut rng = Splitmix64::new(seed);
    let started = Instant::now();
    let mut failures: Vec<String> = Vec::new();
    // "#{op} ok / err" and per-variant error histograms, plus ok-by-kind.
    let mut fillet_err_hist: BTreeMap<&'static str, usize> = BTreeMap::new();
    let mut chamfer_err_hist: BTreeMap<&'static str, usize> = BTreeMap::new();
    let mut ok_by_kind: BTreeMap<String, usize> = BTreeMap::new();
    let (mut fillet_ok, mut fillet_err) = (0_usize, 0_usize);
    let (mut chamfer_ok, mut chamfer_err) = (0_usize, 0_usize);
    let (mut attempts, mut solids_built, mut solids_skipped) = (0_usize, 0_usize, 0_usize);
    let mut class_counts: BTreeMap<&'static str, usize> = BTreeMap::new();
    let (mut t_fillet, mut t_chamfer, mut t_check) = (0.0_f64, 0.0_f64, 0.0_f64);

    let check_ok = |label: &str,
                    result: &Brep,
                    orig_volume: f64,
                    expect: Option<bool>, // Some(true)=remove, Some(false)=add
                    failures: &mut Vec<String>| {
        // expect: Some(true) => result volume must be < original,
        //         Some(false) => result volume must be > original.
        let ctx = label.to_owned();
        if let Err(errors) = validate(result) {
            let msg = format!("{ctx}: Ok result failed validate: {errors:?}");
            eprintln!("FAIL {msg}");
            failures.push(msg);
            return;
        }
        let volume = match mass_properties(result) {
            Ok(m) => m.volume,
            Err(e) => {
                let msg = format!("{ctx}: Ok result mass_properties failed: {e}");
                eprintln!("FAIL {msg}");
                failures.push(msg);
                return;
            }
        };
        if !volume.is_finite() || volume <= 0.0 {
            let msg = format!(
                "{ctx}: Ok result volume {volume} not finite/positive (orig {orig_volume})"
            );
            eprintln!("FAIL {msg}");
            failures.push(msg);
            return;
        }
        if let Some(remove) = expect {
            let slack = DIR_REL_TOL * orig_volume.abs() + 1e-12; // numeric-const: absolute slack at zero volume
            let bad = if remove {
                volume > orig_volume + slack
            } else {
                volume < orig_volume - slack
            };
            // Also treat an (almost) unchanged volume as suspicious only
            // when well beyond the slack-free equality band the check
            // above already covers; equality within slack is tolerated
            // for the tiniest radii.
            if bad {
                let msg = format!(
                    "{ctx}: volume direction wrong: orig={orig_volume:?} result={volume:?} expect {} slack={slack:e}",
                    if remove {
                        "removal (< orig)"
                    } else {
                        "addition (> orig)"
                    }
                );
                eprintln!("FAIL {msg}");
                failures.push(msg);
            }
        }
    };

    // Solids are generated one at a time and iterated in full; the loop
    // stops once at least `count` edge attempts have run.
    while attempts < count {
        let index = solids_built + solids_skipped;
        let spec = gen_solid(&mut rng, index);
        let brep = match build_solid(&spec, tol) {
            Ok(b) => b,
            Err(e) => {
                // Generation is constructed to succeed; a failure here is
                // a generator/builder bug, not an acceptable fuzz outcome.
                let msg = format!("seed={seed} case={index} build failed: {e} spec=[{spec}]");
                eprintln!("FAIL {msg}");
                failures.push(msg);
                solids_skipped += 1;
                continue;
            }
        };
        if let Err(errors) = validate(&brep) {
            let msg = format!(
                "seed={seed} case={index} generated input invalid: {errors:?} spec=[{spec}]"
            );
            eprintln!("FAIL {msg}");
            failures.push(msg);
            solids_skipped += 1;
            continue;
        }
        let orig_volume = match mass_properties(&brep) {
            Ok(m) if m.volume.is_finite() && m.volume > 0.0 => m.volume,
            other => {
                let msg = format!(
                    "seed={seed} case={index} generated input unusable volume {other:?} spec=[{spec}]"
                );
                eprintln!("FAIL {msg}");
                failures.push(msg);
                solids_skipped += 1;
                continue;
            }
        };
        solids_built += 1;

        // Feature size: shortest edge of the solid (for a cylinder, whose
        // rim edges are closed with zero endpoint distance, min(r, h)).
        let feature = if spec.kind == Kind::Cylinder {
            spec.dims[0].min(spec.dims[1])
        } else {
            let shortest = brep
                .edges
                .iter()
                .filter_map(|e| {
                    let a = brep.vertices.get(e.v0.index())?.point;
                    let b = brep.vertices.get(e.v1.index())?.point;
                    let d = a.distance(b);
                    if d > 0.0 && d.is_finite() {
                        Some(d)
                    } else {
                        None
                    }
                })
                .fold(f64::INFINITY, f64::min);
            if shortest.is_finite() {
                shortest
            } else {
                orig_volume.cbrt()
            }
        };

        // All edges, deterministically in index order.
        for (edge_index, _) in brep.edges.iter().enumerate() {
            let edge_id = EdgeId(edge_index as u32);
            let class = classify_edge(&brep, edge_id, tol);
            *class_counts.entry(class.name()).or_default() += 1;
            let radius = feature * rng.log_factor();
            let dist1 = feature * rng.log_factor();
            let dist2 = feature * rng.log_factor();
            attempts += 1;
            // Printed before running so a panic names its repro inputs.
            eprintln!(
                "case solid={index} attempt={attempts}/{count} edge={edge_index} kind={} class={} radius={radius:.12e} dist1={dist1:.12e} dist2={dist2:.12e} feature={feature:.12e} spec=[{spec}]",
                spec.kind.name(),
                class.name(),
            );

            // --- fillet ---
            let fillet_label = format!(
                "seed={seed} case={index} edge={edge_index} kind={} class={} fillet radius={radius:?} spec=[{spec}]",
                spec.kind.name(),
                class.name(),
            );
            let op_started = Instant::now();
            let fillet_result = fillet_edge(&brep, edge_id, radius, tol);
            let fillet_elapsed = op_started.elapsed().as_secs_f64();
            t_fillet += fillet_elapsed;
            if fillet_elapsed > 1.0 {
                eprintln!(
                    "SLOW fillet {fillet_elapsed:.2}s case={index} edge={edge_index} kind={} class={} radius={radius:?}",
                    spec.kind.name(),
                    class.name()
                );
            }
            match fillet_result {
                Ok(result) => {
                    fillet_ok += 1;
                    *ok_by_kind
                        .entry(format!("fillet:{}:{}", spec.kind.name(), class.name()))
                        .or_default() += 1;
                    let expect = match class {
                        EdgeClass::Convex => Some(true),
                        EdgeClass::Reflex => Some(false),
                        // The only non-planar solids generated are solid
                        // cylinders, whose closed rim edges are external
                        // (convex) rims: a rim fillet must remove volume.
                        // (The seam edge is not closed; it stays None and
                        // is expected to Err.)
                        EdgeClass::Unknown
                            if spec.kind == Kind::Cylinder
                                && brep.edge(edge_id).is_some_and(|e| e.v0 == e.v1) =>
                        {
                            Some(true)
                        }
                        EdgeClass::Unknown => None,
                    };
                    let check_started = Instant::now();
                    check_ok(&fillet_label, &result, orig_volume, expect, &mut failures);
                    t_check += check_started.elapsed().as_secs_f64();
                }
                Err(error) => {
                    fillet_err += 1;
                    *fillet_err_hist.entry(fillet_variant(&error)).or_default() += 1;
                }
            }

            // --- chamfer ---
            let chamfer_label = format!(
                "seed={seed} case={index} edge={edge_index} kind={} class={} chamfer dist1={dist1:?} dist2={dist2:?} spec=[{spec}]",
                spec.kind.name(),
                class.name(),
            );
            let op_started = Instant::now();
            let chamfer_result = chamfer_edge(&brep, edge_id, dist1, dist2, tol);
            let chamfer_elapsed = op_started.elapsed().as_secs_f64();
            t_chamfer += chamfer_elapsed;
            if chamfer_elapsed > 1.0 {
                eprintln!(
                    "SLOW chamfer {chamfer_elapsed:.2}s case={index} edge={edge_index} kind={} class={} dist1={dist1:?} dist2={dist2:?}",
                    spec.kind.name(),
                    class.name()
                );
            }
            match chamfer_result {
                Ok(result) => {
                    chamfer_ok += 1;
                    *ok_by_kind
                        .entry(format!("chamfer:{}:{}", spec.kind.name(), class.name()))
                        .or_default() += 1;
                    // A chamfer always cuts material (reflex edges are
                    // rejected NonConvex), so Ok must remove volume.
                    let check_started = Instant::now();
                    check_ok(
                        &chamfer_label,
                        &result,
                        orig_volume,
                        Some(true),
                        &mut failures,
                    );
                    t_check += check_started.elapsed().as_secs_f64();
                }
                Err(error) => {
                    chamfer_err += 1;
                    *chamfer_err_hist.entry(chamfer_variant(&error)).or_default() += 1;
                }
            }
        }
        if solids_built % 10 == 0 {
            eprintln!(
                "progress attempts={attempts}/{count} elapsed={:.1}s fillet_ok={fillet_ok} chamfer_ok={chamfer_ok} t_fillet={t_fillet:.1}s t_chamfer={t_chamfer:.1}s t_check={t_check:.1}s",
                started.elapsed().as_secs_f64()
            );
        }
    }

    let elapsed = started.elapsed().as_secs_f64();
    eprintln!("--- fillet_fuzz counters (seed={seed}, count={count}) ---");
    eprintln!(
        "solids built={solids_built} skipped={solids_skipped} edge-attempts={attempts} (x2 ops)"
    );
    eprintln!("edge classes: {class_counts:?}");
    eprintln!("fillet: ok={fillet_ok} err={fillet_err}");
    for (variant, n) in &fillet_err_hist {
        eprintln!("  fillet err {variant}: {n}");
    }
    eprintln!("chamfer: ok={chamfer_ok} err={chamfer_err}");
    for (variant, n) in &chamfer_err_hist {
        eprintln!("  chamfer err {variant}: {n}");
    }
    eprintln!("ok by kind/class: {ok_by_kind:?}");
    eprintln!(
        "failures={} elapsed={elapsed:.1}s t_fillet={t_fillet:.1}s t_chamfer={t_chamfer:.1}s t_check={t_check:.1}s",
        failures.len()
    );

    assert!(
        failures.is_empty(),
        "fillet/chamfer fuzz found {} failure(s); first: {}\nall (capped): {}",
        failures.len(),
        failures.first().map_or("<none>", String::as_str),
        failures
            .iter()
            .take(20)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

#[test]
fn splitmix64_is_deterministic() {
    let mut first = Splitmix64::new(12345);
    let mut second = Splitmix64::new(12345);
    for _ in 0..64 {
        assert_eq!(first.next_u64(), second.next_u64());
    }
    let mut ranged = Splitmix64::new(7);
    for _ in 0..64 {
        let v = ranged.next_f64();
        assert!((0.0..1.0).contains(&v), "next_f64 out of range: {v}");
    }
    let mut scaled = Splitmix64::new(9);
    for _ in 0..64 {
        let v = scaled.log_factor();
        assert!((0.01..=3.0).contains(&v), "log_factor out of range: {v}");
    }
}
