#!/usr/bin/env node
/**
 * Rebuild the Plumb kernel WASM bundle into `web/public/wasm/`.
 *
 * Runs `cargo build -p plumb-wasm --target wasm32-unknown-unknown --release`
 * followed by the `wasm-bindgen` CLI (`--target web`, which is what
 * `web/src/kernel.ts` dynamically imports). `wasm-pack` is an alternative
 * front-end for the same two steps but is not required.
 *
 * Prerequisites (the script checks for each and prints install instructions
 * instead of guessing):
 *   - cargo/rustc with the `wasm32-unknown-unknown` target
 *     (`rustup target add wasm32-unknown-unknown`)
 *   - the `wasm-bindgen` CLI whose version MATCHES the `wasm-bindgen` crate
 *     version in the workspace `Cargo.lock` (a mismatch fails schema checks).
 *     The CLI is looked up, in order:
 *       1. `$WASM_BINDGEN_CLI` (explicit path)
 *       2. `wasm-bindgen` on PATH
 *       3. `$CARGO_HOME/bin` / `~/.cargo/bin`
 *     Install it with either
 *       cargo install wasm-bindgen-cli --locked --version <lockfile version>
 *     or the prebuilt release archive from
 *       https://github.com/wasm-bindgen/wasm-bindgen/releases
 *     (e.g. `wasm-bindgen-<version>-x86_64-pc-windows-msvc.tar.gz` on Windows,
 *     `...-x86_64-unknown-linux-musl.tar.gz` on Linux,
 *     `...-x86_64-apple-darwin.tar.gz` on macOS), then put the binary on PATH
 *     or set `WASM_BINDGEN_CLI` to it.
 *
 * Set `WASM_BINDGEN_FORCE=1` to use a CLI whose version differs from the
 * lockfile (may fail inside wasm-bindgen if the schemas disagree).
 *
 * Exits non-zero when a prerequisite is missing or a build step fails. On
 * failure the previously built bundle in `web/public/wasm/` is left untouched
 * (the web app still runs: `kernel.ts` falls back per-method when the stale
 * bundle lacks the primitive/boolean exports).
 */
import { spawnSync } from 'node:child_process';
import { existsSync, readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { homedir } from 'node:os';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const scriptDir = dirname(fileURLToPath(import.meta.url));
const webDir = resolve(scriptDir, '..');
const repoRoot = resolve(webDir, '..');
const outDir = join(webDir, 'public', 'wasm');
const isWindows = process.platform === 'win32';
const exe = isWindows ? '.exe' : '';

function run(cmd, args, opts = {}) {
  const result = spawnSync(cmd, args, { stdio: 'inherit', cwd: repoRoot, env: process.env, ...opts });
  return result.status ?? 1;
}

function capture(cmd, args) {
  const result = spawnSync(cmd, args, { encoding: 'utf8', env: process.env });
  if (result.error || result.status !== 0) return null;
  return result.stdout ?? '';
}

function failInstructions(title, lines) {
  console.error(`\n[build-wasm] ${title}`);
  for (const line of lines) console.error(`[build-wasm]   ${line}`);
  console.error('[build-wasm] The existing web/public/wasm bundle (if any) was left unchanged;');
  console.error('[build-wasm] the site still builds and runs via the TypeScript fallback in kernel.ts.');
  process.exit(1);
}

/** Version of the `wasm-bindgen` crate pinned by the workspace Cargo.lock. */
function lockfileWasmBindgenVersion() {
  const lockPath = join(repoRoot, 'Cargo.lock');
  if (!existsSync(lockPath)) return null;
  const text = readFileSync(lockPath, 'utf8');
  const match = text.match(/\[\[package\]\]\s*\nname = "wasm-bindgen"\s*\nversion = "([^"]+)"/);
  return match ? match[1] : null;
}

function findWasmBindgen() {
  const candidates = [];
  if (process.env.WASM_BINDGEN_CLI) candidates.push(process.env.WASM_BINDGEN_CLI);
  candidates.push(`wasm-bindgen${exe}`);
  const cargoHome = process.env.CARGO_HOME || join(homedir(), '.cargo');
  candidates.push(join(cargoHome, 'bin', `wasm-bindgen${exe}`));
  for (const candidate of candidates) {
    if (candidate.includes('/') || candidate.includes('\\')) {
      if (existsSync(candidate)) return candidate;
    } else {
      const out = capture(candidate, ['--version']);
      if (out) return candidate;
    }
  }
  return null;
}

const cargo = process.env.CARGO || `cargo${exe}`;
if (!capture(cargo, ['--version'])) {
  failInstructions('cargo not found on PATH.', [
    'Install Rust from https://rustup.rs, then re-run: npm run build:wasm',
  ]);
}

// Ensure the wasm32 target is installed (best effort via rustup).
const rustup = `rustup${exe}`;
const installedTargets = capture(rustup, ['target', 'list', '--installed']) ?? '';
if (!installedTargets.split(/\r?\n/).includes('wasm32-unknown-unknown')) {
  console.error('[build-wasm] wasm32-unknown-unknown target not installed; trying `rustup target add`...');
  if (run(rustup, ['target', 'add', 'wasm32-unknown-unknown']) !== 0) {
    failInstructions('could not install the wasm32-unknown-unknown target.', [
      'Run manually: rustup target add wasm32-unknown-unknown',
      'Or, without rustup: install the target via your Rust distribution, then re-run npm run build:wasm.',
    ]);
  }
}

const wasmBindgen = findWasmBindgen();
const lockVersion = lockfileWasmBindgenVersion();
if (!wasmBindgen) {
  failInstructions('wasm-bindgen CLI not found (checked $WASM_BINDGEN_CLI, PATH, ~/.cargo/bin).', [
    `Install the CLI matching the Cargo.lock wasm-bindgen version (${lockVersion ?? 'unknown'}), either:`,
    `  cargo install wasm-bindgen-cli --locked --version ${lockVersion ?? '<version>'}`,
    'or download the prebuilt archive for your platform from',
    '  https://github.com/wasm-bindgen/wasm-bindgen/releases',
    'and put wasm-bindgen on PATH or set WASM_BINDGEN_CLI=/path/to/wasm-bindgen.',
    'Equivalent alternative if you prefer wasm-pack:',
    `  wasm-pack build crates/wasm --target web --out-dir ${join('web', 'public', 'wasm')} --out-name plumb_wasm --release`,
  ]);
}

const cliVersionOut = capture(wasmBindgen, ['--version']) ?? '';
const cliVersion = cliVersionOut.trim().split(/\s+/)[1] ?? '';
if (lockVersion && cliVersion && cliVersion !== lockVersion && process.env.WASM_BINDGEN_FORCE !== '1') {
  failInstructions(`wasm-bindgen CLI version mismatch: CLI is ${cliVersion}, Cargo.lock pins ${lockVersion}.`, [
    `Use a matching CLI: cargo install wasm-bindgen-cli --locked --version ${lockVersion}`,
    'or set WASM_BINDGEN_FORCE=1 to try the mismatched CLI anyway.',
  ]);
}
console.error(`[build-wasm] using ${wasmBindgen} (version ${cliVersion || 'unknown'}, lockfile ${lockVersion ?? 'unknown'})`);

console.error('[build-wasm] cargo build -p plumb-wasm --target wasm32-unknown-unknown --release');
if (run(cargo, ['build', '-p', 'plumb-wasm', '--target', 'wasm32-unknown-unknown', '--release']) !== 0) {
  failInstructions('cargo build failed (see output above).', ['Fix the Rust errors, then re-run: npm run build:wasm']);
}

const targetDir = process.env.CARGO_TARGET_DIR
  ? resolve(process.env.CARGO_TARGET_DIR)
  : join(repoRoot, 'target');
const wasmInput = join(targetDir, 'wasm32-unknown-unknown', 'release', 'plumb_wasm.wasm');
if (!existsSync(wasmInput)) {
  failInstructions(`expected build output not found: ${wasmInput}`, [
    'Check CARGO_TARGET_DIR / target-dir config, then re-run: npm run build:wasm',
  ]);
}

mkdirSync(outDir, { recursive: true });
console.error('[build-wasm] wasm-bindgen --target web ...');
if (
  run(wasmBindgen, ['--target', 'web', '--out-dir', outDir, '--out-name', 'plumb_wasm', wasmInput]) !== 0
) {
  failInstructions('wasm-bindgen failed (see output above).', ['Re-run: npm run build:wasm']);
}

// Plain wasm-bindgen does not emit the package.json that wasm-pack writes;
// the site loads the bundle by URL, but emit a minimal manifest for parity
// when starting from a clean tree.
const pkgPath = join(outDir, 'package.json');
if (!existsSync(pkgPath)) {
  writeFileSync(
    pkgPath,
    JSON.stringify(
      {
        name: 'plumb-wasm',
        type: 'module',
        description: 'WebAssembly bindings for the Plumb kernel.',
        main: 'plumb_wasm.js',
        types: 'plumb_wasm.d.ts',
        files: ['plumb_wasm_bg.wasm', 'plumb_wasm.js', 'plumb_wasm.d.ts'],
        sideEffects: ['./snippets/*'],
      },
      null,
      2,
    ) + '\n',
  );
}

// Verify the new primitive/boolean exports actually landed in the JS glue.
const js = readFileSync(join(outDir, 'plumb_wasm.js'), 'utf8');
const expected = ['primitive_mesh', 'primitive_stl', 'boolean_mesh', 'boolean_stl', 'boolean_volume'];
const missing = expected.filter((name) => !js.includes(`export function ${name}`) && !js.includes(name));
if (missing.length > 0) {
  failInstructions(`generated JS is missing exports: ${missing.join(', ')}.`, [
    'The Rust source in crates/wasm/src/lib.rs may lag the bindings; rebuild after updating it.',
  ]);
}
console.error(`[build-wasm] done: ${join(outDir, 'plumb_wasm.js')} + plumb_wasm_bg.wasm (exports verified: ${expected.join(', ')})`);
