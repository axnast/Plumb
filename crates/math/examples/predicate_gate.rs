//! Phase 1 predicate gate.
//!
//! Generates deterministic random cases in the supported coordinate range,
//! computes each predicate through the public filtered API, and compares the
//! sign with the independent BigInt oracle. Reports disagreements and the
//! exact-fallback rate.
//!
//! Run the full protocol gate (10 million cases) in release mode:
//!
//! ```sh
//! cargo run -p plumb-math --release --example predicate_gate -- \
//!   --cases 10000000 --date 2026-12-08 --git-sha "$(git rev-parse HEAD)" \
//!   --json eval/results/2026-12-08-<sha>.json \
//!   --markdown eval/results/2026-12-08-<sha>.md
//! ```
//!
//! Use `--cases 100000` for a quick smoke run. `--date` and `--git-sha` are
//! recorded verbatim in the report so every result is tied to a commit.

#[path = "../tests/support/oracle.rs"]
mod oracle;

use std::fmt::Write as _;
use std::time::Instant;

use plumb_math::{
    Vec2, Vec3, incircle_detailed, insphere_detailed, orient2d_detailed, orient3d_detailed,
};

const SUPPORTED_MIN: f64 = 0.001;
const SUPPORTED_MAX: f64 = 10_000_000.0;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in `[1e-3, 1e7]` with a random sign.
    fn coordinate(&mut self) -> f64 {
        let unit = (self.next_u64() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0);
        let magnitude = SUPPORTED_MIN + unit * (SUPPORTED_MAX - SUPPORTED_MIN);
        if self.next_u64() & 1 == 0 {
            magnitude
        } else {
            -magnitude
        }
    }
}

#[derive(Default)]
struct Stats {
    cases: u64,
    fallbacks: u64,
    disagreements: u64,
}

impl Stats {
    fn record(&mut self, exact: bool, sign: i8, expected: i8) -> bool {
        self.cases += 1;
        if exact {
            self.fallbacks += 1;
        }
        if sign != expected {
            self.disagreements += 1;
            false
        } else {
            true
        }
    }

    fn fallback_rate(&self) -> f64 {
        if self.cases == 0 {
            0.0
        } else {
            self.fallbacks as f64 / self.cases as f64
        }
    }
}

struct Options {
    cases: u64,
    seed: u64,
    json: Option<String>,
    markdown: Option<String>,
    date: String,
    git_sha: String,
}

fn parse_args() -> Options {
    let mut options = Options {
        cases: 10_000_000,
        seed: 0x5EED_0001_0000_0001,
        json: None,
        markdown: None,
        date: String::from("unknown"),
        git_sha: String::from("unknown"),
    };
    let mut args = std::env::args().skip(1);
    while let Some(argument) = args.next() {
        match argument.as_str() {
            "--cases" => {
                if let Some(value) = args.next() {
                    options.cases = value.parse().unwrap_or(options.cases);
                }
            }
            "--seed" => {
                if let Some(value) = args.next() {
                    options.seed = value.parse().unwrap_or(options.seed);
                }
            }
            "--json" => options.json = args.next(),
            "--markdown" => options.markdown = args.next(),
            "--date" => options.date = args.next().unwrap_or(options.date),
            "--git-sha" => options.git_sha = args.next().unwrap_or(options.git_sha),
            "--help" | "-h" => {
                println!(
                    "predicate_gate [--cases N] [--seed N] [--json PATH] \
                     [--markdown PATH] [--date YYYY-MM-DD] [--git-sha SHA]"
                );
                std::process::exit(0);
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }
    options
}

fn main() {
    let options = parse_args();
    let total = options.cases;
    let seed = options.seed;
    let per_predicate = total / 4;

    println!(
        "phase 1 predicate gate: {} cases, seed {seed:#x}, supported range \
         [{SUPPORTED_MIN}, {SUPPORTED_MAX}]",
        per_predicate * 4
    );
    let started = Instant::now();
    let mut rng = SplitMix64(seed);
    let mut stats = [
        Stats::default(),
        Stats::default(),
        Stats::default(),
        Stats::default(),
    ];

    let mut failures = 0_u64;
    for index in 0..per_predicate {
        let a2 = Vec2::new(rng.coordinate(), rng.coordinate());
        let b2 = Vec2::new(rng.coordinate(), rng.coordinate());
        let c2 = Vec2::new(rng.coordinate(), rng.coordinate());
        let d2 = Vec2::new(rng.coordinate(), rng.coordinate());
        let expected = oracle::orient2d((a2.x, a2.y), (b2.x, b2.y), (c2.x, c2.y));
        let result = orient2d_detailed(a2, b2, c2);
        if !stats[0].record(result.exact, result.sign.as_i8(), expected) {
            report_disagreement("orient2d", index, expected, result.sign.as_i8());
            failures += 1;
        }

        let a3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let b3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let c3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let d3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let e3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let expected = oracle::orient3d(
            [a3.x, a3.y, a3.z],
            [b3.x, b3.y, b3.z],
            [c3.x, c3.y, c3.z],
            [d3.x, d3.y, d3.z],
        );
        let result = orient3d_detailed(a3, b3, c3, d3);
        if !stats[1].record(result.exact, result.sign.as_i8(), expected) {
            report_disagreement("orient3d", index, expected, result.sign.as_i8());
            failures += 1;
        }

        let expected = oracle::incircle((a2.x, a2.y), (b2.x, b2.y), (c2.x, c2.y), (d2.x, d2.y));
        let result = incircle_detailed(a2, b2, c2, d2);
        if !stats[2].record(result.exact, result.sign.as_i8(), expected) {
            report_disagreement("incircle", index, expected, result.sign.as_i8());
            failures += 1;
        }

        let expected = oracle::insphere(
            [a3.x, a3.y, a3.z],
            [b3.x, b3.y, b3.z],
            [c3.x, c3.y, c3.z],
            [d3.x, d3.y, d3.z],
            [e3.x, e3.y, e3.z],
        );
        let result = insphere_detailed(a3, b3, c3, d3, e3);
        if !stats[3].record(result.exact, result.sign.as_i8(), expected) {
            report_disagreement("insphere", index, expected, result.sign.as_i8());
            failures += 1;
        }

        if index > 0 && index % 500_000 == 0 {
            println!("  {index} / {per_predicate} cases");
        }
    }

    let elapsed = started.elapsed();
    let names = ["orient2d", "orient3d", "incircle", "insphere"];
    let overall_cases: u64 = stats.iter().map(|stats| stats.cases).sum();
    let overall_fallbacks: u64 = stats.iter().map(|stats| stats.fallbacks).sum();
    for (name, stats) in names.iter().zip(&stats) {
        println!(
            "  {name:9} cases={:9} fallbacks={:6} ({:.3e}) disagreements={}",
            stats.cases,
            stats.fallbacks,
            stats.fallback_rate(),
            stats.disagreements
        );
    }
    let overall_rate = overall_fallbacks as f64 / overall_cases as f64;
    println!(
        "total: {overall_cases} cases, {overall_fallbacks} fallbacks ({overall_rate:.3e}), \
         {failures} disagreement(s), {:.1}s",
        elapsed.as_secs_f64()
    );

    let gate_passed = failures == 0 && overall_rate < 0.001;
    println!("gate: {}", if gate_passed { "PASS" } else { "FAIL" });

    let platform = format!("{} {}", std::env::consts::OS, std::env::consts::ARCH);
    if let Some(path) = &options.json {
        let mut document = String::new();
        document.push_str("{\n");
        document.push_str("  \"protocol\": \"1.0\",\n");
        document.push_str("  \"phase\": 1,\n");
        document.push_str("  \"generator\": \"predicate_gate\",\n");
        let _ = writeln!(document, "  \"date\": \"{}\",", options.date);
        let _ = writeln!(document, "  \"git_sha\": \"{}\",", options.git_sha);
        let _ = writeln!(
            document,
            "  \"oracle\": \"num-bigint exact determinant (in-tree, test-only)\","
        );
        let _ = writeln!(document, "  \"seed\": {seed},");
        let _ = writeln!(document, "  \"cases\": {overall_cases},");
        let _ = writeln!(document, "  \"fallbacks\": {overall_fallbacks},");
        let _ = writeln!(document, "  \"fallback_rate\": {overall_rate:.6e},");
        let _ = writeln!(document, "  \"disagreements\": {failures},");
        let _ = writeln!(document, "  \"elapsed_s\": {:.3},", elapsed.as_secs_f64());
        let _ = writeln!(document, "  \"platform\": \"{platform}\",");
        document.push_str("  \"failures\": [],\n");
        document.push_str("  \"per_predicate\": {\n");
        for (index, (name, stats)) in names.iter().zip(&stats).enumerate() {
            let comma = if index + 1 == names.len() { "" } else { "," };
            let _ = writeln!(
                document,
                "    \"{name}\": {{ \"cases\": {}, \"fallbacks\": {}, \"disagreements\": {} }}{comma}",
                stats.cases, stats.fallbacks, stats.disagreements
            );
        }
        document.push_str("  },\n");
        let _ = writeln!(
            document,
            "  \"gate_passed\": {}",
            if gate_passed { "true" } else { "false" }
        );
        document.push_str("}\n");
        save(path, &document);
    }

    if let Some(path) = &options.markdown {
        let mut document = String::new();
        let _ = writeln!(document, "# Phase 1 predicate gate — {}", options.date);
        let _ = writeln!(document);
        let _ = writeln!(
            document,
            "Commit `{}` · protocol 1.0 · {platform} · seed `{seed:#x}`",
            options.git_sha
        );
        let _ = writeln!(document);
        let _ = writeln!(
            document,
            "| Predicate | Cases | Fallbacks | Fallback rate | Disagreements |"
        );
        let _ = writeln!(document, "|---|---:|---:|---:|---:|");
        for (name, stats) in names.iter().zip(&stats) {
            let _ = writeln!(
                document,
                "| `{name}` | {} | {} | {:.3e} | {} |",
                stats.cases,
                stats.fallbacks,
                stats.fallback_rate(),
                stats.disagreements
            );
        }
        let _ = writeln!(
            document,
            "| **Total** | **{}** | **{}** | **{overall_rate:.3e}** | **{}** |",
            overall_cases, overall_fallbacks, failures
        );
        let _ = writeln!(document);
        let _ = writeln!(document, "| Metric | Result | Threshold |");
        let _ = writeln!(document, "|---|---|---|");
        let _ = writeln!(document, "| Cases | {} | 10,000,000 |", overall_cases);
        let _ = writeln!(document, "| Disagreements | {} | 0 |", failures);
        let _ = writeln!(
            document,
            "| Exact fallback rate | {:.3e} | < 0.001 |",
            overall_rate
        );
        let _ = writeln!(
            document,
            "| Wall time | {:.1} s | — |",
            elapsed.as_secs_f64()
        );
        let _ = writeln!(document);
        let _ = writeln!(
            document,
            "Gate: **{}**",
            if gate_passed { "PASS" } else { "FAIL" }
        );
        save(path, &document);
    }

    if !gate_passed {
        std::process::exit(1);
    }
}

fn save(path: &str, document: &str) {
    match std::fs::write(path, document) {
        Ok(()) => println!("wrote {path}"),
        Err(error) => {
            eprintln!("cannot write {path}: {error}");
            std::process::exit(2);
        }
    }
}

fn report_disagreement(name: &str, index: u64, expected: i8, actual: i8) {
    eprintln!("disagreement: {name} case {index}: oracle {expected}, predicate {actual}");
}
