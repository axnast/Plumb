# Frozen manifests

Before the Phase 8 gate this directory holds:

- `C3-manifest.json` — the exact ABC file list with a SHA256 per file, the
  upstream repository/commit, the licence note and the fetch instructions. The
  models themselves are never redistributed.
- `C5-cases.json` — generated from `eval/heldout/manifest.json` at the gate,
  hash-verified, run once and then archived with the result.

Nothing in this directory may change after a gate has been run against it.
