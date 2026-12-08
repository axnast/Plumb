//! Phase 3 solid gate.
//!
//! Builds box B-reps across the supported coordinate range, validates them,
//! tessellates them and compares the analytic mass properties with the exact
//! closed form. Gate: 100% valid, 100% watertight, volume and area relative
//! error at most `1e-9`.
//!
//! ```sh
//! cargo run -p plumb-topo --release --example solid_gate -- \
//!   --date 2026-12-08 --git-sha <sha> --json eval/results/<date>-<sha>.json
//! ```

use std::fmt::Write as _;

use plumb_math::{Tol, Vec3};
use plumb_topo::{box_brep, tessellate, validate};

// Pre-registered gate and the supported coordinate range of the kernel.
const RELATIVE_GATE: f64 = 1e-9; // numeric-const: protocol threshold, volume/area relative error
const TINY: f64 = 1e-3; // numeric-const: smallest supported coordinate magnitude
const HUGE: f64 = 1e7; // numeric-const: largest supported coordinate magnitude

struct Record {
    size: Vec3,
    valid: bool,
    watertight: bool,
    volume_rel: f64,
    area_rel: f64,
    centroid: f64,
    triangles: usize,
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

    let sizes = [
        Vec3::splat(TINY),
        Vec3::splat(1.0),
        Vec3::new(10.0, 20.0, 30.0),
        Vec3::new(TINY, HUGE, 1.0),
        Vec3::splat(HUGE),
    ];

    let mut records = Vec::new();
    let mut failures = 0_u64;
    println!("phase 3 solid gate (relative gate {RELATIVE_GATE:e})");
    for size in sizes {
        let expected_volume = size.x * size.y * size.z;
        let expected_area = 2.0 * (size.x * size.y + size.y * size.z + size.z * size.x);
        let brep = match box_brep(size) {
            Ok(brep) => brep,
            Err(error) => {
                eprintln!("box {size:?}: {error}");
                failures += 1;
                continue;
            }
        };
        let validation = validate(&brep);
        let mesh = tessellate(&brep, Tol::STANDARD);
        let (valid, volume, area, centroid) = match &validation {
            Ok(validation) => (
                true,
                validation.mass.volume,
                validation.mass.area,
                validation.mass.centroid.length(),
            ),
            Err(errors) => {
                eprintln!("box {size:?}: {errors:?}");
                (false, 0.0, 0.0, 0.0)
            }
        };
        let (watertight, triangles) = match &mesh {
            Ok(mesh) => (mesh.is_watertight(), mesh.triangle_count()),
            Err(error) => {
                eprintln!("box {size:?}: {error}");
                (false, 0)
            }
        };
        let volume_rel = ((volume - expected_volume) / expected_volume).abs();
        let area_rel = ((area - expected_area) / expected_area).abs();
        let centroid = centroid / size.length();
        let pass = valid
            && watertight
            && volume_rel <= RELATIVE_GATE
            && area_rel <= RELATIVE_GATE
            && centroid <= RELATIVE_GATE;
        if !pass {
            failures += 1;
        }
        println!(
            "  {:<28} valid={valid} watertight={watertight} vol={volume_rel:.3e} area={area_rel:.3e} centroid={centroid:.3e} tris={triangles} {}",
            format!("{:.0e}x{:.0e}x{:.0e}", size.x, size.y, size.z),
            if pass { "ok" } else { "FAIL" }
        );
        records.push(Record {
            size,
            valid,
            watertight,
            volume_rel,
            area_rel,
            centroid,
            triangles,
        });
    }

    let gate = failures == 0;
    println!(
        "{} primitive(s), {failures} failure(s), gate: {}",
        records.len(),
        if gate { "PASS" } else { "FAIL" }
    );

    if let Some(path) = json_path {
        let mut document = String::new();
        document.push_str("{\n");
        document.push_str("  \"protocol\": \"1.0\",\n");
        document.push_str("  \"phase\": 3,\n");
        document.push_str("  \"generator\": \"solid_gate\",\n");
        let _ = writeln!(document, "  \"date\": \"{date}\",");
        let _ = writeln!(document, "  \"git_sha\": \"{git_sha}\",");
        let _ = writeln!(
            document,
            "  \"platform\": \"{} {}\",",
            std::env::consts::OS,
            std::env::consts::ARCH
        );
        let _ = writeln!(document, "  \"relative_gate\": {RELATIVE_GATE:e},");
        document.push_str("  \"primitives\": [\n");
        for (index, record) in records.iter().enumerate() {
            let comma = if index + 1 == records.len() { "" } else { "," };
            let _ = writeln!(
                document,
                "    {{ \"kind\": \"box\", \"size\": [{}, {}, {}], \"valid\": {}, \"watertight\": {}, \"volume_rel\": {:.3e}, \"area_rel\": {:.3e}, \"centroid_rel\": {:.3e}, \"triangles\": {} }}{comma}",
                record.size.x,
                record.size.y,
                record.size.z,
                record.valid,
                record.watertight,
                record.volume_rel,
                record.area_rel,
                record.centroid,
                record.triangles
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
