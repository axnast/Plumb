//! Developer task runner. Run `cargo xtask help`.

#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("xtask: {message}");
            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let command = args.next().unwrap_or_else(|| "help".to_string());
    match command.as_str() {
        "ci" => {
            fmt()?;
            clippy()?;
            test()?;
            lint_tolerances()?;
            Ok(())
        }
        "fmt" => fmt(),
        "clippy" => clippy(),
        "test" => test(),
        "lint-tolerances" => lint_tolerances(),
        "web" => run_command("npm", &["--prefix", "web", "run", "build"]),
        "help" | "--help" | "-h" => {
            print_help();
            Ok(())
        }
        other => Err(format!(
            "unknown command `{other}` (try `cargo xtask help`)"
        )),
    }
}

fn print_help() {
    println!(
        "Plumb developer tasks\n\n\
         Usage: cargo xtask <command>\n\n\
         Commands:\n\
           ci               fmt --check, clippy, test, tolerance lint\n\
           fmt              cargo fmt --all -- --check\n\
           clippy           cargo clippy --workspace --all-targets\n\
           test             cargo test --workspace --all-features\n\
           lint-tolerances  forbid stray epsilon literals outside math::tol\n\
           web              npm --prefix web run build"
    );
}

fn run_command(program: &str, args: &[&str]) -> Result<(), String> {
    let status = spawn(program, args).map_err(|e| format!("failed to launch `{program}`: {e}"))?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("`{program} {}` failed", args.join(" ")))
    }
}

/// Spawn a program, falling back to the `.cmd` shim on Windows. `CreateProcess`
/// does not apply `PATHEXT`, so `npm` (which is `npm.cmd` there) is not found
/// by its bare name.
fn spawn(program: &str, args: &[&str]) -> std::io::Result<std::process::ExitStatus> {
    match Command::new(program).args(args).status() {
        Err(error)
            if cfg!(windows)
                && error.kind() == std::io::ErrorKind::NotFound
                && Path::new(program).extension().is_none() =>
        {
            Command::new(format!("{program}.cmd")).args(args).status()
        }
        result => result,
    }
}

fn cargo(args: &[&str]) -> Result<(), String> {
    run_command("cargo", args)
}

fn fmt() -> Result<(), String> {
    cargo(&["fmt", "--all", "--", "--check"])
}

fn clippy() -> Result<(), String> {
    cargo(&[
        "clippy",
        "--workspace",
        "--all-targets",
        "--all-features",
        "--",
        "-D",
        "warnings",
    ])
}

fn test() -> Result<(), String> {
    cargo(&["test", "--workspace", "--all-features"])
}

fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .map_or_else(|| PathBuf::from("."), Path::to_path_buf)
}

/// The kernel has exactly one source of tolerances. This lint rejects
/// tolerance-like literals in library code unless the line is explicitly
/// annotated with `// numeric-const: <reason>`.
fn lint_tolerances() -> Result<(), String> {
    let root = workspace_root();
    let crates = root.join("crates");
    let mut files = Vec::new();
    collect_rs_files(&crates, &mut files)?;

    let mut violations: Vec<String> = Vec::new();
    for path in files {
        let relative = path
            .strip_prefix(&root)
            .unwrap_or(&path)
            .to_string_lossy()
            .replace('\\', "/");

        // The tolerance module itself defines the constants.
        if relative == "crates/math/src/tol.rs" {
            continue;
        }
        // Test-support and xtask are tooling, not kernel decision code.
        if relative.starts_with("crates/test-support/") || relative.starts_with("xtask/") {
            continue;
        }

        let text = fs::read_to_string(&path)
            .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
        let library_text = text.split("#[cfg(test)]").next().unwrap_or("");
        for (line_number, line) in library_text.lines().enumerate() {
            let trimmed = line.trim_start();
            if trimmed.starts_with("//") {
                continue;
            }
            if line.contains("// numeric-const:") {
                continue;
            }
            if has_epsilon_literal(line) {
                violations.push(format!("{}:{}: {}", relative, line_number + 1, line.trim()));
            }
        }
    }

    if violations.is_empty() {
        println!("tolerance lint: ok");
        Ok(())
    } else {
        for v in &violations {
            eprintln!("{v}");
        }
        Err(format!(
            "{} tolerance literal(s) found; use plumb_math::tol or annotate with `// numeric-const: <reason>`",
            violations.len()
        ))
    }
}

fn has_epsilon_literal(line: &str) -> bool {
    line.contains("1e-")
        || line.contains("1E-")
        || line.contains("1.0e-")
        || line.contains("EPSILON")
}

fn collect_rs_files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<(), String> {
    let entries = fs::read_dir(dir).map_err(|e| format!("cannot read {}: {e}", dir.display()))?;
    for entry in entries {
        let entry = entry.map_err(|e| format!("cannot read {}: {e}", dir.display()))?;
        let path = entry.path();
        if path.is_dir() {
            collect_rs_files(&path, out)?;
        } else if path.extension().is_some_and(|ext| ext == "rs") {
            out.push(path);
        }
    }
    Ok(())
}
