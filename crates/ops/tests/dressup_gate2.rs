//! Analytic dress-up gate beyond the OCC `fillet_gate` corpus: composed
//! chains of the single-edge [`fillet_edge`] / [`chamfer_edge`] ops whose
//! resulting volumes are checked against values computed in-test from the
//! profile / cross-section geometry (Pappus), not by re-running the op.
//!
//! Cases:
//! 1. A stepped shaft revolved about Y (flange - neck - flange): both
//!    reflex shoulders are filleted, then all four outer flange rims are
//!    chamfered, sequentially. The expected volume is the analytic shaft
//!    volume plus two shoulder-round additions minus four rim-chamfer
//!    removals, each term from its meridian cross-section.
//! 2. A box with edges filleted sequentially (each remaining edge
//!    re-found by its original endpoints segment). Known limitation,
//!    pinned by the test: the first four mutually disjoint edges succeed
//!    (volumes strictly decrease), but the fifth edge shares a corner
//!    with an earlier fillet, whose cylindrical face is a non-planar
//!    endpoint face that `collect_cap` rejects with `DegenerateEdge` —
//!    corner-junction patches are not yet supported. The test asserts
//!    exactly that boundary instead of twelve successes.
//! 3. A cone frustum with both rim fillets: the expected loss is the
//!    Pappus (kite-minus-sector) rim-corner volume at each rim.
//! 4. Negative cases on the shaft: an over-size shoulder fillet radius
//!    and a chamfer on the reflex shoulder must return errors, not panic.

use plumb_math::{TOL_ANG, TOL_LEN_MAX, Tol, Vec2, Vec3};
use plumb_ops::{ChamferError, FilletError, chamfer_edge, fillet_edge, revolve_wire};
use plumb_topo::{
    Brep, CurveGeom, EdgeId, SurfaceGeom, box_brep, cone_brep, mass_properties, validate,
};

const EDGE_MATCH_TOL: f64 = 1e-6; // numeric-const: rim centre/radius and segment-parameter agreement tolerance
const SEGMENT_MATCH_TOL: f64 = 1e-4; // numeric-const: endpoint-on-original-edge-segment tolerance in mm
const SHAFT_REL_TOL: f64 = 1e-6; // numeric-const: analytic shaft volume gate tolerance (relative)
const CONE_REL_TOL: f64 = 1e-5; // numeric-const: analytic cone volume gate tolerance (relative)
const BOX_REF_REL_TOL: f64 = 1e-12; // numeric-const: deterministic reference-loop agreement bound (relative)

/// Loosest valid tolerance for the straight box fillets: the op samples
/// its trim arcs at a tolerance-driven density, and the box assertions
/// (monotone decrease, reference-loop agreement) do not need the finest
/// sampling; the rim cases below keep [`Tol::STANDARD`] because their
/// analytic volume tolerances are tight.
const BOX_TOL: Tol = Tol::new(TOL_LEN_MAX, TOL_ANG);

fn volume_of(brep: &Brep) -> f64 {
    mass_properties(brep).expect("mass properties").volume
}

fn assert_valid(brep: &Brep, context: &str) {
    if let Err(errors) = validate(brep) {
        panic!("{context}: result must validate, got {errors:?}");
    }
}

/// Full-circle rim edge with the given centre (on the Y axis for the
/// revolved shaft, on the Z axis for the cone) and radius.
fn find_rim_edge(brep: &Brep, centre: Vec3, radius: f64) -> EdgeId {
    for (index, edge) in brep.edges.iter().enumerate() {
        if let CurveGeom::Circle(circle) = brep.curves[edge.curve.index()]
            && circle.center.distance(centre) < EDGE_MATCH_TOL
            && (circle.radius - radius).abs() < EDGE_MATCH_TOL
        {
            return EdgeId(index as u32);
        }
    }
    panic!("rim edge centre {centre:?} radius {radius} not found");
}

/// The straight edge currently lying on the original segment `a -> b`:
/// each neighbouring fillet trims the ends of its neighbouring edges, so
/// the surviving edge's endpoints lie on (not necessarily at the ends of)
/// the original segment. The longest such line edge is the survivor
/// (stitching may leave shorter collinear pieces, never a longer one).
fn find_edge_on_segment(brep: &Brep, a: Vec3, b: Vec3) -> EdgeId {
    let ab = b - a;
    let length_squared = ab.length_squared();
    let on_segment = |point: Vec3| -> bool {
        let t = (point - a).dot(ab) / length_squared;
        (-EDGE_MATCH_TOL..=1.0 + EDGE_MATCH_TOL).contains(&t)
            && (point - (a + ab * t)).length() < SEGMENT_MATCH_TOL
    };
    let mut best: Option<(f64, EdgeId)> = None;
    for (index, edge) in brep.edges.iter().enumerate() {
        if !matches!(brep.curves[edge.curve.index()], CurveGeom::Line(_)) {
            continue;
        }
        let p = brep.vertices[edge.v0.index()].point;
        let q = brep.vertices[edge.v1.index()].point;
        let segment_length = p.distance(q);
        if segment_length > EDGE_MATCH_TOL
            && on_segment(p)
            && on_segment(q)
            && best.is_none_or(|(best_length, _)| segment_length > best_length)
        {
            best = Some((segment_length, EdgeId(index as u32)));
        }
    }
    best.map(|(_, edge)| edge)
        .unwrap_or_else(|| panic!("no surviving straight edge on segment {a:?} -> {b:?}"))
}

/// Pappus volume of one right-angle rim corner region (the `r` by `r`
/// square at the rim minus the quarter disk of radius `r` at the square's
/// far corner), revolved about the axis. `ic` is the sign of the cap
/// face's inward radial direction from the rim (`+1` outward along the
/// cap, `-1` back across the cap).
fn rim_corner_volume(rim_radius: f64, ic: f64, radius: f64) -> f64 {
    let r = radius;
    let square_moment = r * r * (rim_radius + ic * r / 2.0);
    let disk_area = std::f64::consts::PI * r * r / 4.0;
    let disk_centroid = rim_radius + ic * r - ic * 4.0 * r / (3.0 * std::f64::consts::PI);
    2.0 * std::f64::consts::PI * (square_moment - disk_area * disk_centroid)
}

/// Pappus volume of one external rim chamfer triangle (equal legs `d`
/// along the cap and the lateral face): area `d^2 / 2`, centroid radius
/// `R - d / 3`.
fn outer_rim_chamfer_volume(rim_radius: f64, distance: f64) -> f64 {
    let d = distance;
    2.0 * std::f64::consts::PI * (rim_radius - d / 3.0) * (d * d / 2.0)
}

/// Pappus volume of one cone-rim fillet corner region. In the meridian
/// (radial, cap-outward axial) cross-section the region is bounded by the
/// two face segments from the rim point `P` to the tangent points and the
/// fillet arc between them. It equals the kite `P-T_cap-C-T_lat` (with
/// `C` the arc centre) minus the circular sector at `C`: the kite splits
/// into the two triangles `P-T_cap-C` and `P-C-T_lat`, and the sector has
/// sweep `pi - phi` (the quadrilateral has right angles at both tangent
/// points and wedge angle `phi` at `P`) with its centroid on the bisector
/// from `C` toward `P` at distance `4r sin(alpha/2) / (3 alpha)`.
/// `u = (ur, 0)` is the cap inward direction and `v = (vr, vz)` the unit
/// lateral generatrix into its face, both in (radial, cap-outward) axes.
fn cone_rim_corner_volume(rim_radius: f64, ur: f64, vr: f64, vz: f64, radius: f64) -> f64 {
    let r = radius;
    let phi = (ur * vr).acos();
    let tangent = r / (phi * 0.5).tan();
    let p_rim = (rim_radius, 0.0);
    let p_cap = (rim_radius + ur * tangent, 0.0);
    let p_lat = (rim_radius + vr * tangent, vz * tangent);
    let bis_len = ((ur + vr) * (ur + vr) + vz * vz).sqrt();
    let (bis_r, bis_z) = ((ur + vr) / bis_len, vz / bis_len);
    let centre_dist = r / (phi * 0.5).sin();
    let centre = (rim_radius + bis_r * centre_dist, bis_z * centre_dist);
    let triangle_moment = |a: (f64, f64), b: (f64, f64), c: (f64, f64)| -> f64 {
        let area = ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)).abs() / 2.0;
        area * (a.0 + b.0 + c.0) / 3.0
    };
    let kite_moment = triangle_moment(p_rim, p_cap, centre) + triangle_moment(p_rim, centre, p_lat);
    let alpha = std::f64::consts::PI - phi;
    let sector_centroid_dist = 4.0 * r * (alpha * 0.5).sin() / (3.0 * alpha);
    let sector_area = 0.5 * r * r * alpha;
    let sector_moment = sector_area * (centre.0 - bis_r * sector_centroid_dist);
    2.0 * std::f64::consts::PI * (kite_moment - sector_moment)
}

/// Stepped shaft profile dimensions, shared by the shaft and negative
/// cases: flange radius 5 (y 0..3), neck radius 2 (y 3..7), flange
/// radius 5 (y 7..10), revolved about the sketch Y axis.
const FLANGE_R: f64 = 5.0;
const NECK_R: f64 = 2.0;

fn stepped_shaft() -> Brep {
    let profile = [
        Vec2::new(0.0, 0.0),
        Vec2::new(FLANGE_R, 0.0),
        Vec2::new(FLANGE_R, 3.0),
        Vec2::new(NECK_R, 3.0),
        Vec2::new(NECK_R, 7.0),
        Vec2::new(FLANGE_R, 7.0),
        Vec2::new(FLANGE_R, 10.0),
        Vec2::new(0.0, 10.0),
    ];
    revolve_wire(&profile, Tol::STANDARD).expect("stepped shaft revolve")
}

#[test]
fn stepped_shaft_shoulders_and_outer_rims_match_analytic_volume() {
    let tol = Tol::STANDARD;
    let fillet_r = 0.5;
    let chamfer_d = 0.4;
    let mut current = stepped_shaft();

    // Both reflex shoulders (neck bases at y = 3 and y = 7): the round
    // adds the rim-corner region at major radius NECK_R + fillet_r.
    for shoulder_y in [3.0, 7.0] {
        let edge = find_rim_edge(&current, Vec3::new(0.0, shoulder_y, 0.0), NECK_R);
        current = fillet_edge(&current, edge, fillet_r, tol)
            .unwrap_or_else(|e| panic!("shoulder fillet at y={shoulder_y} failed: {e}"));
    }
    // All four outer flange rims (the y = 3 and y = 7 rims survive the
    // shoulder rounds untouched at radius FLANGE_R).
    for rim_y in [0.0, 3.0, 7.0, 10.0] {
        let edge = find_rim_edge(&current, Vec3::new(0.0, rim_y, 0.0), FLANGE_R);
        current = chamfer_edge(&current, edge, chamfer_d, chamfer_d, tol)
            .unwrap_or_else(|e| panic!("outer rim chamfer at y={rim_y} failed: {e}"));
    }
    assert_valid(&current, "stepped shaft");

    // Analytic expectation from the profile geometry only: base shaft
    // volume, plus two shoulder rounds (cap inward is +radial there),
    // minus four external rim chamfers. The dressed regions are disjoint
    // (shoulder tangents stop at radius 2.5 / neck offsets 0.5; chamfer
    // tangents stop at radius 4.6 / flange offsets 0.4), so the terms add.
    let base = std::f64::consts::PI
        * (FLANGE_R * FLANGE_R * 3.0 + NECK_R * NECK_R * 4.0 + FLANGE_R * FLANGE_R * 3.0);
    let added = 2.0 * rim_corner_volume(NECK_R, 1.0, fillet_r);
    let removed = 4.0 * outer_rim_chamfer_volume(FLANGE_R, chamfer_d);
    let expected = base + added - removed;
    let actual = volume_of(&current);
    let rel = (actual - expected).abs() / expected.abs();
    eprintln!(
        "shaft: expected={expected:.12} actual={actual:.12} rel={rel:.3e} (base={base:.12} +2*shoulder={added:.12} -4*chamfer={removed:.12})"
    );
    assert!(
        rel < SHAFT_REL_TOL,
        "shaft volume {actual} vs analytic {expected} (rel {rel:e})"
    );
    let torus_count = current
        .surfaces
        .iter()
        .filter(|surface| matches!(surface, SurfaceGeom::Torus(_)))
        .count();
    assert!(
        torus_count >= 2,
        "both shoulder rounds must be torus faces, found {torus_count}"
    );
}

#[test]
fn cone_frustum_both_rim_fillets_match_pappus_loss() {
    let tol = Tol::STANDARD;
    // cone_brep(5, 3, 10): bottom radius 5 at z = 0, top radius 3 at
    // z = 10, slant sqrt(2^2 + 10^2).
    let (r_bottom, r_top, height): (f64, f64, f64) = (5.0, 3.0, 10.0);
    let fillet_r = 0.5;
    let slant = ((r_bottom - r_top) * (r_bottom - r_top) + height * height).sqrt();

    let mut current = cone_brep(r_bottom, r_top, height).expect("cone frustum");
    // Top rim first, then the bottom rim (unchanged by the top fillet).
    let top_edge = find_rim_edge(&current, Vec3::new(0.0, 0.0, height), r_top);
    current = fillet_edge(&current, top_edge, fillet_r, tol).expect("cone top rim fillet");
    let bottom_edge = find_rim_edge(&current, Vec3::ZERO, r_bottom);
    current = fillet_edge(&current, bottom_edge, fillet_r, tol).expect("cone bottom rim fillet");
    assert_valid(&current, "cone frustum");

    let torus_count = current
        .surfaces
        .iter()
        .filter(|surface| matches!(surface, SurfaceGeom::Torus(_)))
        .count();
    assert!(
        torus_count >= 2,
        "both rim fillets must be torus faces, found {torus_count}"
    );

    // Analytic expectation: frustum volume minus the two Pappus rim
    // losses. Top rim: cap inward is -radial, generatrix into the cone
    // face is (+2/slant radial, -10/slant cap-outward). Bottom rim: cap
    // inward is -radial, generatrix is (-2/slant, -10/slant) in the same
    // (radial, cap-outward) axes. The losses are disjoint (tangent
    // distance ~0.41 / ~0.61 along a ~10.2 slant).
    let original = std::f64::consts::PI * height / 3.0
        * (r_bottom * r_bottom + r_bottom * r_top + r_top * r_top);
    let top_loss = cone_rim_corner_volume(r_top, -1.0, 2.0 / slant, -height / slant, fillet_r);
    let bottom_loss =
        cone_rim_corner_volume(r_bottom, -1.0, -2.0 / slant, -height / slant, fillet_r);
    let expected = original - top_loss - bottom_loss;
    let actual = volume_of(&current);
    let rel = (actual - expected).abs() / expected.abs();
    eprintln!(
        "cone: expected={expected:.12} actual={actual:.12} rel={rel:.3e} (original={original:.12} -top={top_loss:.12} -bottom={bottom_loss:.12}) torus_faces={torus_count}"
    );
    assert!(
        rel < CONE_REL_TOL,
        "cone volume {actual} vs analytic {expected} (rel {rel:e})"
    );
}

/// The twelve original edges of the `size`-centred box, grouped by
/// direction (edges parallel to Z first, then X, then Y) so the sequence
/// is deterministic and its first group is a set of mutually disjoint
/// edges.
fn box_original_edges(half: f64) -> Vec<(Vec3, Vec3)> {
    let corner = |index: u32| {
        Vec3::new(
            if index & 1 == 1 { half } else { -half },
            if index & 2 == 2 { half } else { -half },
            if index & 4 == 4 { half } else { -half },
        )
    };
    let mut edges: Vec<(Vec3, Vec3)> = Vec::new();
    for a in 0..8_u32 {
        for bit in [1_u32, 2, 4] {
            let b = a ^ bit;
            if a < b {
                edges.push((corner(a), corner(b)));
            }
        }
    }
    let direction_rank = |a: Vec3, b: Vec3| {
        let d = b - a;
        if d.z.abs() > half {
            0
        } else if d.x.abs() > half {
            1
        } else {
            2
        }
    };
    edges.sort_by_key(|&(a, b)| direction_rank(a, b));
    edges
}

/// Fillet box edges sequentially, re-finding each by the segment of its
/// original endpoints. Returns the solid, the volume before the first
/// fillet and after each success, and the first failure as
/// `(step_index, error)` if any.
fn fillet_box_edges_sequentially(
    track_steps: bool,
) -> (Brep, Vec<f64>, Option<(usize, FilletError)>) {
    let half = 2.0;
    let radius = 0.4;
    let mut current = box_brep(Vec3::splat(2.0 * half)).expect("box");
    let mut volumes: Vec<f64> = Vec::new();
    if track_steps {
        volumes.push(volume_of(&current));
    }
    for (step, &(a, b)) in box_original_edges(half).iter().enumerate() {
        let edge = find_edge_on_segment(&current, a, b);
        match fillet_edge(&current, edge, radius, BOX_TOL) {
            Ok(next) => {
                current = next;
                if track_steps {
                    volumes.push(volume_of(&current));
                }
            }
            Err(e) => return (current, volumes, Some((step, e))),
        }
    }
    (current, volumes, None)
}

#[test]
fn box_sequential_fillets_stop_at_first_corner_junction() {
    // Pinned limitation (see module docs): four disjoint edges fillet,
    // the fifth — the first to share a corner with an earlier fillet —
    // fails with DegenerateEdge because the earlier cylinder face is a
    // non-planar endpoint face. No corner patch exists yet.
    let (result, volumes, failure) = fillet_box_edges_sequentially(true);
    assert_valid(&result, "box after four disjoint fillets");
    assert_eq!(
        volumes.len(),
        5,
        "initial volume plus four successes: {volumes:?}"
    );
    for window in volumes.windows(2) {
        assert!(
            window[1] < window[0],
            "box volume must strictly decrease at every step: {volumes:?}"
        );
    }
    let (step, error) = failure.expect("fifth edge must hit the corner-junction limit");
    assert_eq!(step, 4, "first corner-sharing edge index");
    assert!(
        matches!(error, FilletError::DegenerateEdge),
        "expected DegenerateEdge at the corner junction, got {error}"
    );
    eprintln!("box: steps={volumes:?} stopped at step {step} with {error}");

    // Consistency check only: a second sequential run through the same
    // helper must reproduce the same four-step volume. This guards
    // against nondeterminism / hidden state; it is not an analytic value.
    let (_, _, reference_failure, reference_volume) = {
        let (reference, reference_volumes, failure) = fillet_box_edges_sequentially(true);
        let v = *reference_volumes.last().expect("reference last volume");
        (reference, reference_volumes, failure, v)
    };
    let last_volume = *volumes.last().expect("last volume");
    let rel = (reference_volume - last_volume).abs() / last_volume.abs();
    assert!(
        reference_failure.is_some(),
        "reference run must also stop at the corner"
    );
    assert!(
        rel < BOX_REF_REL_TOL,
        "reference loop volume {reference_volume} vs first run {last_volume} (rel {rel:e})"
    );
}

#[test]
fn negative_cases_return_errors_not_panics() {
    let shaft = stepped_shaft();
    let shoulder = find_rim_edge(&shaft, Vec3::new(0.0, 3.0, 0.0), NECK_R);

    // The shoulder annulus is FLANGE_R - NECK_R = 3 wide; a radius of
    // 3.5 reaches outside it and must be rejected, not panic.
    let oversized = fillet_edge(&shaft, shoulder, 3.5, Tol::STANDARD);
    eprintln!("negative fillet r=3.5: {oversized:?}");
    assert!(matches!(oversized, Err(FilletError::RadiusTooLarge { .. })));

    // A chamfer on the reflex shoulder would add material; chamfers only
    // remove it, so this is the non-convex rejection.
    let reflex_chamfer = chamfer_edge(&shaft, shoulder, 0.5, 0.5, Tol::STANDARD);
    eprintln!("negative chamfer on shoulder: {reflex_chamfer:?}");
    assert!(matches!(reflex_chamfer, Err(ChamferError::NonConvex)));
}
