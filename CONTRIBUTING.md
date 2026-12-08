# Contributing to Plumb

## Sign-off (DCO)

Every commit must be signed off under the Developer Certificate of Origin:

```sh
git commit -s -m "geom: add plane-cylinder intersection"
```

This certifies you wrote the contribution or have the right to submit it under
Apache-2.0. No separate CLA is required.

## Workflow

- `main` is always buildable and deployable. Use short-lived branches.
- Required checks: `cargo fmt --check`, `cargo clippy -- -D warnings`,
  `cargo test --workspace --all-features`, the tolerance lint, and the web build.
- Every phase ends with tests, docs and a git tag (`v0.1.0`, `v0.2.0`, ...).

## Non-negotiable review rules

1. **No new tolerance constants.** Use `plumb_math::tol`. If a numeric constant
   is genuinely required by a numerical method, annotate the line with
   `// numeric-const: <reason>`; CI enforces this.
2. **No epsilon logic in predicates.** Exact predicates decide topology. If you
   find yourself writing `abs(x) < eps` in an orientation or sidedness test,
   stop.
3. **The validator runs last.** From Phase 3 on, every operation returns a
   validated solid or an error. Never merge something the validator rejects.
4. **Every bug gets a corpus case** under `corpus/failures/` before the fix.
   Cases only get added, never deleted.
5. **No `unsafe`.** The workspace forbids it.
6. **Determinism.** No `HashMap` iteration in output paths; use `BTreeMap` or
   sorted vectors. Fixed ray directions and fixed perturbation sequences.
7. **No copied OCCT code.** Algorithms come from papers and public
   documentation. OCCT is a test oracle only.

## Commit messages

`<area>: <imperative summary>` — e.g. `math: implement filtered orient3d`,
`topo: validate Euler characteristic`, `web: add face picking`.

## Documentation

Update `docs/DECISIONS.md` for any decision that is expensive to reverse, and
`docs/TOLERANCE.md` only through a deliberate policy change (new ADR).
