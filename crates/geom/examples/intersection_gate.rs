//! Phase 2 intersection gate.
//!
//! Runs the marching intersector on a fixed set of analytic surface pairs,
//! checks the number of traced branches against the known answer where one is
//! known, and requires every traced point to be within `TOL_LEN / 10` of the
//! second surface.
//!
//! ```sh
//! cargo run -p plumb-geom --release --example intersection_gate -- \
//!   --date 2026-12-08 --git-sha <sha> --json eval/results/<date>-<sha>.json
//! ```

use std::fmt::Write as _;

use plumb_geom::{
    Cone, Cylinder, MarchSettings, Plane, Sphere, Surface, Torus, intersect_surfaces,
};
use plumb_math::{Tol, Vec2, Vec3};
use std::f64::consts::{FRAC_PI_2, PI};

struct Case {
    name: &'static str,
    first: Box<dyn Surface>,
    range1: (Vec2, Vec2),
    second: Box<dyn Surface>,
    range2: (Vec2, Vec2),
    /// Known branch count, or `None` when only the residual is gated.
    expected: Option<usize>,
}

fn wide() -> (Vec2, Vec2) {
    (Vec2::splat(-10.0), Vec2::splat(10.0))
}

fn sphere_range() -> (Vec2, Vec2) {
    (Vec2::new(-PI, -FRAC_PI_2), Vec2::new(PI, FRAC_PI_2))
}

fn ring_range() -> (Vec2, Vec2) {
    (Vec2::new(-PI, -PI), Vec2::new(PI, PI))
}

fn cases() -> Vec<Case> {
    let plane = |z: f64| -> Box<dyn Surface> {
        Box::new(Plane::from_normal(Vec3::new(0.0, 0.0, z), Vec3::Z).expect("valid plane"))
    };
    let sphere = |r: f64, c: Vec3| -> Box<dyn Surface> {
        Box::new(Sphere::new(c, r).expect("valid sphere"))
    };
    let cylinder = |axis: Vec3| -> Box<dyn Surface> {
        Box::new(Cylinder::new(Vec3::ZERO, axis, 1.0).expect("valid cylinder"))
    };
    vec![
        Case {
            name: "plane-sphere-equator",
            first: plane(0.0),
            range1: wide(),
            second: sphere(1.0, Vec3::ZERO),
            range2: sphere_range(),
            expected: Some(1),
        },
        Case {
            name: "plane-sphere-offset",
            first: plane(0.5),
            range1: wide(),
            second: sphere(1.0, Vec3::ZERO),
            range2: sphere_range(),
            expected: Some(1),
        },
        Case {
            name: "plane-cylinder-parallel",
            first: Box::new(Plane::from_normal(Vec3::ZERO, Vec3::X).expect("valid plane")),
            range1: wide(),
            second: cylinder(Vec3::Z),
            range2: (Vec2::new(-PI, -10.0), Vec2::new(PI, 10.0)),
            expected: Some(2),
        },
        Case {
            name: "plane-torus-offset",
            first: plane(0.5),
            range1: wide(),
            second: Box::new(Torus::new(Vec3::ZERO, Vec3::Z, 2.0, 1.0).expect("valid torus")),
            range2: ring_range(),
            expected: Some(2),
        },
        Case {
            name: "sphere-sphere",
            first: sphere(2.0, Vec3::ZERO),
            range1: sphere_range(),
            second: sphere(2.0, Vec3::new(2.0, 0.0, 0.0)),
            range2: sphere_range(),
            expected: Some(1),
        },
        Case {
            name: "sphere-cylinder-coaxial",
            first: sphere(2.0, Vec3::ZERO),
            range1: sphere_range(),
            second: cylinder(Vec3::Z),
            range2: (Vec2::new(-PI, -5.0), Vec2::new(PI, 5.0)),
            expected: Some(2),
        },
        Case {
            name: "plane-cone",
            first: plane(1.0),
            range1: wide(),
            second: Box::new(
                Cone::new(Vec3::ZERO, Vec3::Z, std::f64::consts::FRAC_PI_4).expect("valid cone"),
            ),
            range2: (Vec2::new(-PI, 0.0), Vec2::new(PI, 10.0)),
            expected: Some(1),
        },
        Case {
            name: "cylinder-cylinder-perpendicular",
            first: cylinder(Vec3::Z),
            range1: (Vec2::new(-PI, -5.0), Vec2::new(PI, 5.0)),
            second: cylinder(Vec3::X),
            range2: (Vec2::new(-PI, -5.0), Vec2::new(PI, 5.0)),
            expected: None,
        },
    ]
}

fn main() {
    let mut json_path = None;
    let mut date = String::from("unknown");
    let mut git_sha = String::from("unknown");
    let mut args = std::env::args().skip(1);
    while let Some(argument) = args.next() {
        match argument.as_str() {
            "--json" => json_path = args.next(),
            "--date" => date = args.next().unwrap_or(date),
            "--git-sha" => git_sha = args.next().unwrap_or(git_sha),
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }

    let residual_gate = Tol::STANDARD.len / 10.0;
    let settings = MarchSettings::default();
    let mut failures = 0_u64;
    let mut records = Vec::new();
    println!("phase 2 intersection gate (residual <= {residual_gate:e})");
    for case in &cases() {
        let result = intersect_surfaces(
            &*case.first,
            case.range1,
            &*case.second,
            case.range2,
            &settings,
            Tol::STANDARD,
        );
        let branches = result.branches.len();
        let residual_ok = result.residual_max <= residual_gate;
        let count_ok = case.expected.is_none_or(|expected| expected == branches);
        let pass = residual_ok && count_ok;
        if !pass {
            failures += 1;
        }
        println!(
            "  {:<32} branches={:<3} expected={:<5} residual={:.3e} {}",
            case.name,
            branches,
            case.expected.map_or("n/a".to_string(), |e| e.to_string()),
            result.residual_max,
            if pass { "ok" } else { "FAIL" }
        );
        records.push((
            case.name,
            branches,
            case.expected,
            result.residual_max,
            result.point_count(),
            pass,
        ));
    }

    let gate = failures == 0;
    println!(
        "{} case(s), {failures} failure(s), gate: {}",
        records.len(),
        if gate { "PASS" } else { "FAIL" }
    );

    if let Some(path) = json_path {
        let mut document = String::new();
        document.push_str("{\n");
        document.push_str("  \"protocol\": \"1.0\",\n");
        document.push_str("  \"phase\": 2,\n");
        document.push_str("  \"generator\": \"intersection_gate\",\n");
        let _ = writeln!(document, "  \"date\": \"{date}\",");
        let _ = writeln!(document, "  \"git_sha\": \"{git_sha}\",");
        let _ = writeln!(
            document,
            "  \"platform\": \"{} {}\",",
            std::env::consts::OS,
            std::env::consts::ARCH
        );
        let _ = writeln!(document, "  \"residual_gate\": {residual_gate:e},");
        document.push_str("  \"cases\": [\n");
        for (index, (name, branches, expected, residual, points, pass)) in
            records.iter().enumerate()
        {
            let comma = if index + 1 == records.len() { "" } else { "," };
            let expected = expected.map_or("null".to_string(), |e| e.to_string());
            let _ = writeln!(
                document,
                "    {{ \"name\": \"{name}\", \"branches\": {branches}, \"expected\": {expected}, \"residual_max\": {residual:.3e}, \"points\": {points}, \"passed\": {pass} }}{comma}"
            );
        }
        document.push_str("  ],\n");
        let _ = writeln!(document, "  \"failures\": {failures},");
        let _ = writeln!(
            document,
            "  \"gate_passed\": {}",
            if gate { "true" } else { "false" }
        );
        document.push_str("}\n");
        match std::fs::write(&path, document) {
            Ok(()) => println!("wrote {path}"),
            Err(error) => {
                eprintln!("cannot write {path}: {error}");
                std::process::exit(2);
            }
        }
    }
    if !gate {
        std::process::exit(1);
    }
}
