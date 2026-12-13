//! Deterministic seeded fuzz for `boolean_solids` panic-freedom (Phase 8).
//!
//! Generates random primitive pairs (box/cylinder/cone/sphere/torus with
//! random rigid transforms), runs union/intersection/difference on each pair
//! and asserts:
//!
//! * no panic (a panic anywhere in the engine fails this test outright),
//! * every `Ok` result passes `plumb_topo::validate` and has a finite,
//!   positive volume via `mass_properties`,
//! * volume identities hold within 1e-6 relative when the needed results
//!   are available (`Err(Empty)` counts as volume 0):
//!   `V(A∪B) + V(A∩B) ≈ V(A) + V(B)` and `V(A−B) ≈ V(A) − V(A∩B)`.
//!
//! `Err` from the boolean itself is acceptable (hard cases may be
//! unsupported) and is counted, not failed.
//!
//! Deterministic by default. Override with environment variables:
//! `PLUMB_FUZZ_SEED` (u64, default [`DEFAULT_SEED`]) and `PLUMB_FUZZ_COUNT`
//! (default [`DEFAULT_COUNT`] primitive pairs, i.e. 3 booleans per pair).
//! Run with `--nocapture` to see per-case and counter output.
//!
//! Curved pairs are hard-capped. The arrangement path behind every
//! non-planar pair costs tens of seconds per boolean in release (measured
//! 25-70s per boolean for one sphere/cylinder pair), while box/box pairs
//! take ~0.01s, so an uncapped mix cannot fit the runtime budget. At the
//! default count the caps are: at most 3 curved pairs in total, at most 1
//! involving a sphere, at most 1 involving a torus (which may be
//! torus/torus), and `subtract` runs on at most 1 curved pair, and only
//! when neither side is a sphere/torus (union+intersect still run on all
//! curved pairs, so the union volume identity is checked wherever
//! possible; the subtract identity is exercised by every box/box pair).
//! All caps scale with `PLUMB_FUZZ_COUNT` via the clamps in the test body.

use std::collections::BTreeMap;
use std::fmt;
use std::time::Instant;

use plumb_math::{Quat, Tol, Transform, Vec3};
use plumb_ops::{BooleanError, BooleanOp, boolean_solids};
use plumb_topo::{
    Brep, box_brep, cone_brep, cylinder_brep, mass_properties, sphere_brep, torus_brep, validate,
};

const DEFAULT_SEED: u64 = 0xFEED_5EED_1234_5678;
const DEFAULT_COUNT: usize = 300;
const REL_TOL: f64 = 1e-6; // numeric-const: volume identity relative tolerance

// ---------------------------------------------------------------------------
// splitmix64 PRNG (no external crates).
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
        // Top 53 bits.
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }

    fn below(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

// ---------------------------------------------------------------------------
// Primitive specs.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Box,
    Cylinder,
    Cone,
    Sphere,
    Torus,
}

impl Kind {
    fn name(self) -> &'static str {
        match self {
            Kind::Box => "box",
            Kind::Cylinder => "cylinder",
            Kind::Cone => "cone",
            Kind::Sphere => "sphere",
            Kind::Torus => "torus",
        }
    }
}

/// A primitive to build, before its rigid transform.
///
/// `p` holds the kind's dimensions: box `(dx, dy, dz)`, cylinder
/// `(r, h, _)`, cone `(r1, r2, h)`, sphere `(r, _, _)`, torus `(R, r, _)`.
#[derive(Clone, Copy, Debug)]
struct PrimSpec {
    kind: Kind,
    p: [f64; 3],
    translation: Vec3,
    axis: Vec3,
    angle: f64,
}

impl fmt::Display for PrimSpec {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let dims = match self.kind {
            Kind::Box => format!("dx={:?},dy={:?},dz={:?}", self.p[0], self.p[1], self.p[2]),
            Kind::Cylinder => format!("r={:?},h={:?}", self.p[0], self.p[1]),
            Kind::Cone => format!("r1={:?},r2={:?},h={:?}", self.p[0], self.p[1], self.p[2]),
            Kind::Sphere => format!("r={:?}", self.p[0]),
            Kind::Torus => format!("R={:?},r={:?}", self.p[0], self.p[1]),
        };
        write!(
            f,
            "{}({}) t=({:?},{:?},{:?}) axis=({:?},{:?},{:?}) angle={:?}",
            self.kind.name(),
            dims,
            self.translation.x,
            self.translation.y,
            self.translation.z,
            self.axis.x,
            self.axis.y,
            self.axis.z,
            self.angle,
        )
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

/// Pick a kind by weight, downgrading rolls whose budget is exhausted:
/// sphere/torus rolls fall back to cylinder, and any curved roll falls
/// back to box when no curved pair budget remains. Callers guarantee
/// `allow_sphere`/`allow_torus` imply `allow_curved`.
fn pick_kind(
    rng: &mut Splitmix64,
    allow_curved: bool,
    allow_sphere: bool,
    allow_torus: bool,
) -> Kind {
    let rolled = match rng.below(100) {
        0..=29 => Kind::Box,
        30..=54 => Kind::Cylinder,
        55..=69 => Kind::Cone,
        70..=87 => Kind::Sphere,
        _ => Kind::Torus,
    };
    match rolled {
        Kind::Sphere if !allow_sphere => {
            if allow_curved {
                Kind::Cylinder
            } else {
                Kind::Box
            }
        }
        Kind::Torus if !allow_torus => {
            if allow_curved {
                Kind::Cylinder
            } else {
                Kind::Box
            }
        }
        Kind::Cylinder | Kind::Cone if !allow_curved => Kind::Box,
        other => other,
    }
}

fn gen_prim(
    rng: &mut Splitmix64,
    translation_span: f64,
    allow_curved: bool,
    allow_sphere: bool,
    allow_torus: bool,
) -> PrimSpec {
    let kind = pick_kind(rng, allow_curved, allow_sphere, allow_torus);
    let p = match kind {
        Kind::Box => [
            rng.range(0.8, 3.0),
            rng.range(0.8, 3.0),
            rng.range(0.8, 3.0),
        ],
        Kind::Cylinder => [rng.range(0.5, 1.5), rng.range(0.8, 3.0), 0.0],
        Kind::Cone => [
            rng.range(0.5, 1.5),
            rng.range(0.3, 1.5),
            rng.range(0.8, 3.0),
        ],
        Kind::Sphere => [rng.range(0.6, 1.6), 0.0, 0.0],
        // Keep minor < major so the torus is a plain ring torus.
        Kind::Torus => [rng.range(0.9, 1.8), rng.range(0.35, 0.7), 0.0],
    };
    PrimSpec {
        kind,
        p,
        translation: Vec3::new(
            rng.range(-translation_span, translation_span),
            rng.range(-translation_span, translation_span),
            rng.range(-translation_span, translation_span),
        ),
        axis: random_unit_axis(rng),
        angle: rng.range(0.0, std::f64::consts::TAU),
    }
}

fn build(spec: &PrimSpec) -> Brep {
    let centred = |brep: Brep, dz: f64| {
        if dz == 0.0 {
            brep
        } else {
            brep.transformed(Transform::from_parts(
                Quat::IDENTITY,
                Vec3::new(0.0, 0.0, dz),
                1.0,
            ))
        }
    };
    let brep = match spec.kind {
        Kind::Box => box_brep(Vec3::new(spec.p[0], spec.p[1], spec.p[2])),
        // Cylinder/cone primitives span z = 0..h; recentre like the corpus
        // runner so transforms rotate about the middle.
        Kind::Cylinder => cylinder_brep(spec.p[0], spec.p[1]).map(|b| centred(b, -spec.p[1] / 2.0)),
        Kind::Cone => {
            cone_brep(spec.p[0], spec.p[1], spec.p[2]).map(|b| centred(b, -spec.p[2] / 2.0))
        }
        Kind::Sphere => sphere_brep(spec.p[0]),
        Kind::Torus => torus_brep(spec.p[0], spec.p[1]),
    };
    let brep = brep.expect("generated primitive dimensions must be valid");
    brep.transformed(Transform::from_parts(
        Quat::from_axis_angle(spec.axis, spec.angle),
        spec.translation,
        1.0,
    ))
}

// ---------------------------------------------------------------------------
// Boolean outcome bookkeeping.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
enum Outcome {
    /// `Ok` and `validate` clean; payload is the volume.
    Ok(f64),
    /// `Ok` but `validate` failed (recorded as a failure); payload is the
    /// volume when `mass_properties` succeeded.
    InvalidOk(Option<f64>),
    /// `Err(BooleanError::Empty)`: legitimately no solid, volume 0.
    Empty,
    /// Any other `Err`.
    Err,
}

impl Outcome {
    /// Volume usable in an identity: `Empty` counts as 0, other errors
    /// disqualify the identity check.
    fn identity_volume(self) -> Option<f64> {
        match self {
            Outcome::Ok(v) => Some(v),
            Outcome::InvalidOk(v) => v,
            Outcome::Empty => Some(0.0),
            Outcome::Err => None,
        }
    }

    fn index(self) -> usize {
        match self {
            Outcome::Ok(_) => 0,
            Outcome::Empty => 1,
            Outcome::Err => 2,
            Outcome::InvalidOk(_) => 3,
        }
    }
}

fn op_name(op: BooleanOp) -> &'static str {
    match op {
        BooleanOp::Union => "union",
        BooleanOp::Intersection => "intersect",
        BooleanOp::Difference => "subtract",
    }
}

struct CaseCtx {
    seed: u64,
    index: usize,
    a: PrimSpec,
    b: PrimSpec,
}

impl CaseCtx {
    fn describe(&self, what: &str, detail: &str) -> String {
        format!(
            "seed={} case={} {}: {} | A=[{}] B=[{}]",
            self.seed, self.index, what, detail, self.a, self.b
        )
    }
}

fn run_op(op: BooleanOp, a: &Brep, b: &Brep, ctx: &CaseCtx, failures: &mut Vec<String>) -> Outcome {
    match boolean_solids(a, b, op, Tol::STANDARD) {
        Ok(result) => {
            let volume = mass_properties(&result).map(|m| m.volume).ok();
            if let Err(errors) = validate(&result) {
                let msg = ctx.describe(
                    op_name(op),
                    &format!("Ok result failed validate: {errors:?}"),
                );
                eprintln!("FAIL {msg}");
                failures.push(msg);
                Outcome::InvalidOk(volume)
            } else {
                match volume {
                    Some(v) if v.is_finite() && v > 0.0 => Outcome::Ok(v),
                    other => {
                        let msg = ctx.describe(
                            op_name(op),
                            &format!("Ok result has unusable volume {other:?}"),
                        );
                        eprintln!("FAIL {msg}");
                        failures.push(msg);
                        Outcome::InvalidOk(volume)
                    }
                }
            }
        }
        Err(BooleanError::Empty) => {
            if op == BooleanOp::Union {
                // Two non-empty solids cannot have an empty union.
                let msg = ctx.describe(op_name(op), "union returned Empty");
                eprintln!("FAIL {msg}");
                failures.push(msg);
            }
            Outcome::Empty
        }
        Err(error) => {
            let _ = error;
            Outcome::Err
        }
    }
}

fn check_close(
    what: &str,
    lhs: f64,
    rhs: f64,
    scale: f64,
    ctx: &CaseCtx,
    failures: &mut Vec<String>,
) {
    let tol = REL_TOL * scale.abs() + 1e-9; // numeric-const: absolute slack at zero scale
    if (lhs - rhs).abs() > tol {
        let msg = ctx.describe(
            "volume-identity",
            &format!(
                "{what}: lhs={lhs:?} rhs={rhs:?} |diff|={:?} allowed={tol:?}",
                (lhs - rhs).abs()
            ),
        );
        eprintln!("FAIL {msg}");
        failures.push(msg);
    }
}

// ---------------------------------------------------------------------------
// The fuzz test.
// ---------------------------------------------------------------------------

#[test]
fn boolean_fuzz_panic_freedom_and_volume_identities() {
    let seed: u64 = std::env::var("PLUMB_FUZZ_SEED")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(DEFAULT_SEED);
    let count: usize = std::env::var("PLUMB_FUZZ_COUNT")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(DEFAULT_COUNT);
    // Runtime caps (see module docs): curved arrangement booleans are
    // tens of seconds each here, box/box booleans are ~0.01s.
    let curved_cap = (count / 100).clamp(2, 4);
    let sphere_cap = (count / 300).clamp(1, 2);
    let torus_cap = (count / 300).clamp(1, 2);
    let torus_torus_cap = 1_usize;
    let curved_subtract_cap = 1_usize;

    eprintln!(
        "boolean_fuzz: seed={seed} count={count} curved_cap={curved_cap} sphere_cap={sphere_cap} torus_cap={torus_cap} torus_torus_cap={torus_torus_cap} curved_subtract_cap={curved_subtract_cap}"
    );

    let mut rng = Splitmix64::new(seed);
    let started = Instant::now();
    // (pair label, op) -> [ok, empty, err, invalid-ok]
    let mut stats: BTreeMap<(String, &'static str), [usize; 4]> = BTreeMap::new();
    let mut failures: Vec<String> = Vec::new();
    let mut identity_checks = 0_usize;
    let mut curved_used = 0_usize;
    let mut sphere_used = 0_usize;
    let mut torus_used = 0_usize;
    let mut torus_torus_used = 0_usize;
    let mut curved_subtract_used = 0_usize;

    for index in 0..count {
        let allow_curved_a = curved_used < curved_cap;
        let a = gen_prim(
            &mut rng,
            0.8,
            allow_curved_a,
            allow_curved_a && sphere_used < sphere_cap,
            allow_curved_a && torus_used < torus_cap,
        );
        let curved_so_far = curved_used + usize::from(a.kind != Kind::Box);
        let sphere_so_far = sphere_used + usize::from(a.kind == Kind::Sphere);
        let torus_so_far = torus_used + usize::from(a.kind == Kind::Torus);
        let allow_curved_b = curved_so_far < curved_cap || curved_used < curved_cap;
        let b_allow_sphere = allow_curved_b && sphere_so_far < sphere_cap;
        // A torus/torus pair spends the single torus budget once.
        let b_allow_torus = allow_curved_b
            && (torus_so_far < torus_cap
                || (a.kind == Kind::Torus && torus_torus_used < torus_torus_cap));
        let b = gen_prim(&mut rng, 1.5, allow_curved_b, b_allow_sphere, b_allow_torus);
        if a.kind != Kind::Box || b.kind != Kind::Box {
            curved_used += 1;
        }
        if a.kind == Kind::Sphere || b.kind == Kind::Sphere {
            sphere_used += 1;
        }
        if a.kind == Kind::Torus || b.kind == Kind::Torus {
            torus_used += 1;
        }
        if a.kind == Kind::Torus && b.kind == Kind::Torus {
            torus_torus_used += 1;
        }
        let ctx = CaseCtx { seed, index, a, b };
        // Printed before running so a panic names its case.
        eprintln!("case {index}/{count}: A=[{a}] B=[{b}]");

        let brep_a = build(&a);
        let brep_b = build(&b);
        if let Err(errors) = validate(&brep_a) {
            let msg = ctx.describe("input-a", &format!("generated input invalid: {errors:?}"));
            eprintln!("FAIL {msg}");
            failures.push(msg);
            continue;
        }
        if let Err(errors) = validate(&brep_b) {
            let msg = ctx.describe("input-b", &format!("generated input invalid: {errors:?}"));
            eprintln!("FAIL {msg}");
            failures.push(msg);
            continue;
        }
        let va = match mass_properties(&brep_a) {
            Ok(m) if m.volume.is_finite() && m.volume > 0.0 => m.volume,
            other => {
                let msg = ctx.describe("input-a", &format!("unusable volume {other:?}"));
                eprintln!("FAIL {msg}");
                failures.push(msg);
                continue;
            }
        };
        let vb = match mass_properties(&brep_b) {
            Ok(m) if m.volume.is_finite() && m.volume > 0.0 => m.volume,
            other => {
                let msg = ctx.describe("input-b", &format!("unusable volume {other:?}"));
                eprintln!("FAIL {msg}");
                failures.push(msg);
                continue;
            }
        };

        let pair_label = format!("{}x{}", a.kind.name(), b.kind.name());
        // Box/box pairs run all three ops. Curved pairs always run
        // union+intersect (the union identity), but subtract only on the
        // first `curved_subtract_cap` cylinder/cone curved pairs — never
        // on sphere/torus pairs (runtime budget; see module docs).
        let is_curved = a.kind != Kind::Box || b.kind != Kind::Box;
        let sphere_or_torus = matches!(a.kind, Kind::Sphere | Kind::Torus)
            || matches!(b.kind, Kind::Sphere | Kind::Torus);
        let do_subtract = if is_curved {
            if !sphere_or_torus && curved_subtract_used < curved_subtract_cap {
                curved_subtract_used += 1;
                true
            } else {
                false
            }
        } else {
            true
        };
        let mut ops = vec![BooleanOp::Union, BooleanOp::Intersection];
        if do_subtract {
            ops.push(BooleanOp::Difference);
        }
        let (mut union, mut intersect, mut subtract) = (None, None, None);
        for op in ops {
            let op_started = Instant::now();
            let outcome = run_op(op, &brep_a, &brep_b, &ctx, &mut failures);
            eprintln!(
                "  {} {:.2}s outcome-index={}",
                op_name(op),
                op_started.elapsed().as_secs_f64(),
                outcome.index()
            );
            match op {
                BooleanOp::Union => union = Some(outcome),
                BooleanOp::Intersection => intersect = Some(outcome),
                BooleanOp::Difference => subtract = Some(outcome),
            }
            stats.entry((pair_label.clone(), op_name(op))).or_default()[outcome.index()] += 1;
        }

        // Volume identities (Empty counts as 0; hard errors skip the check).
        if let (Some(vu), Some(vi)) = (
            union.and_then(Outcome::identity_volume),
            intersect.and_then(Outcome::identity_volume),
        ) {
            identity_checks += 1;
            check_close(
                "V(union)+V(intersect) vs V(A)+V(B)",
                vu + vi,
                va + vb,
                va + vb,
                &ctx,
                &mut failures,
            );
        }
        if let (Some(vd), Some(vi)) = (
            subtract.and_then(Outcome::identity_volume),
            intersect.and_then(Outcome::identity_volume),
        ) {
            identity_checks += 1;
            check_close(
                "V(subtract) vs V(A)-V(intersect)",
                vd,
                va - vi,
                va,
                &ctx,
                &mut failures,
            );
        }

        // Cheap bounds from any single successful op.
        let slack = |scale: f64| REL_TOL * scale.abs() + 1e-9; // numeric-const: absolute slack at zero scale
        if let Some(Outcome::Ok(vu)) = union {
            if vu + slack(va + vb) < va.max(vb) {
                let msg = ctx.describe(
                    "bounds",
                    &format!("V(union)={vu:?} < max(V(A),V(B))={:?}", va.max(vb)),
                );
                eprintln!("FAIL {msg}");
                failures.push(msg);
            }
        }
        if let Some(Outcome::Ok(vi)) = intersect {
            if vi - slack(va + vb) > va.min(vb) {
                let msg = ctx.describe(
                    "bounds",
                    &format!("V(intersect)={vi:?} > min(V(A),V(B))={:?}", va.min(vb)),
                );
                eprintln!("FAIL {msg}");
                failures.push(msg);
            }
        }
        if let Some(Outcome::Ok(vd)) = subtract {
            if vd - slack(va) > va {
                let msg = ctx.describe("bounds", &format!("V(subtract)={vd:?} > V(A)={va:?}"));
                eprintln!("FAIL {msg}");
                failures.push(msg);
            }
        }

        if (index + 1) % 50 == 0 {
            eprintln!(
                "progress {}/{count} elapsed={:.1}s curved={curved_used}/{curved_cap} sphere={sphere_used}/{sphere_cap} torus={torus_used}/{torus_cap} torus_torus={torus_torus_used}",
                index + 1,
                started.elapsed().as_secs_f64()
            );
        }
    }

    eprintln!("--- boolean_fuzz counters (seed={seed}, count={count}) ---");
    eprintln!("pair x op: ok / empty / err / invalid-ok");
    let mut totals = [0_usize; 4];
    for ((pair, op), row) in &stats {
        eprintln!(
            "{pair} {op}: {} / {} / {} / {}",
            row[0], row[1], row[2], row[3]
        );
        for (total, cell) in totals.iter_mut().zip(row.iter()) {
            *total += *cell;
        }
    }
    eprintln!(
        "TOTAL: ok={} empty={} err={} invalid-ok={} identity-checks={} failures={} curved={} sphere={} torus={} torus-torus={} curved-subtracts={} elapsed={:.1}s",
        totals[0],
        totals[1],
        totals[2],
        totals[3],
        identity_checks,
        failures.len(),
        curved_used,
        sphere_used,
        torus_used,
        torus_torus_used,
        curved_subtract_used,
        started.elapsed().as_secs_f64(),
    );

    assert!(
        failures.is_empty(),
        "boolean fuzz found {} failure(s); first: {}",
        failures.len(),
        failures.first().map_or("<none>", String::as_str)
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
}
