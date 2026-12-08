# Phase 1 report — exact predicates

**Tag:** `v0.1.0` · **Date:** 2026-12-08

## Scope

Phase 1 delivers the four exact-sign predicates that every later topology
decision depends on:

| Predicate | Meaning |
|---|---|
| `orient2d` | turn direction of `a → b → c` |
| `orient3d` | which side of the oriented plane `a → b → c` contains `d` |
| `incircle` | is `d` inside the circle through a CCW triangle `a, b, c` |
| `insphere` | is `e` inside the sphere through a positively oriented tetrahedron `a, b, c, d` |

They take no `Tol` and return `Sign::{Negative, Zero, Positive}`. The
`*_detailed` variants also report whether the exact fallback ran.

## Design

Each predicate evaluates the determinant and a permanent bound in `f64`
(`crates/math/src/predicates.rs`). When

```text
|det| > safety · permanent
```

the sign is exact by the error bound and is returned without allocation.
Otherwise the same determinant is recomputed with zero-eliminated expansions:

- exact products and sums (`two_product`, `two_sum`, `two_diff`),
- expansion addition and multiplication,
- cofactor determinants up to 4×4,
- sign taken from the largest non-zero component of the expansion.

The safety factors are conservative floating-point bounds, not geometric
tolerances (ADR-0018). Exactness is guaranteed for finite inputs in the
supported coordinate range `1e-3 … 1e7` mm, where no intermediate product
underflows or overflows.

## Verification

### Independent oracle

`crates/math/tests/support/oracle.rs` decomposes each `f64` into an exact
integer mantissa and power-of-two exponent, then evaluates the determinant over
`num-bigint`. It shares no code with the predicate implementations.

Used by:

- `crates/math/src/predicates.rs` unit tests: random and near-degenerate inputs
  through the expansion path directly;
- `crates/math/tests/predicates.rs`: 512 property cases per predicate through
  the public filtered API, plus a deterministic fallback-rate check;
- `crates/math/examples/predicate_gate.rs`: the Phase 1 gate below.

### Unit and property tests

- 41 unit tests in `plumb-math` (known values, degeneracies, forced fallback,
  expansion-vs-BigInt properties, near-collinear / near-cocircular /
  near-cospherical cases).
- 6 integration tests, including 512 random public-API comparisons per
  predicate and a 100,000-case fallback-rate check per predicate
  (threshold `< 1e-3`).

### Phase 1 gate

Command:

```sh
cargo run -p plumb-math --release --example predicate_gate -- \
  --cases 10000000 --date 2026-12-08 \
  --git-sha c99339a31c098d670dca7c1f45ea9baa3537fb16 \
  --json eval/results/2026-12-08-c99339a31c098d670dca7c1f45ea9baa3537fb16.json \
  --markdown eval/results/2026-12-08-c99339a31c098d670dca7c1f45ea9baa3537fb16.md
```

Result: **PASS**, run on 2026-12-08 (Windows x86_64, release build) against code
commit `c99339a`.

| Predicate | Cases | Fallbacks | Fallback rate | Disagreements |
|---|---:|---:|---:|---:|
| `orient2d` | 2,500,000 | 0 | 0.0 | 0 |
| `orient3d` | 2,500,000 | 0 | 0.0 | 0 |
| `incircle` | 2,500,000 | 0 | 0.0 | 0 |
| `insphere` | 2,500,000 | 0 | 0.0 | 0 |
| **Total** | **10,000,000** | **0** | **0.0** | **0** |

| Metric | Result | Threshold |
|---|---|---|
| Cases | 10,000,000 | 10,000,000 |
| Disagreements with the BigInt oracle | **0** | 0 |
| Exact fallback rate | **0.0** | `< 0.001` |
| Wall time | 147.6 s | — |

The machine-readable report is
`eval/results/2026-12-08-c99339a31c098d670dca7c1f45ea9baa3537fb16.json`; the
generated table is the adjacent `.md` file. The fallback path was not needed by
these uniformly random cases, but it is exercised by the unit and property tests
above, including near-collinear, near-cocircular and near-cospherical inputs.

## Limitations

- Exactness assumes supported-range coordinates; non-finite or extreme values
  are outside the contract and are treated as a caller bug.
- The expansion fallback allocates and is much slower than the filter. It is
  expected to run on degeneracies only; the gate measures its frequency.
- The filter bounds are deliberately conservative. They can only cause extra
  fallbacks, never a wrong sign, provided the bound analysis holds.

## Next phase

Phase 2: curves, surfaces and intersections, building on these predicates.
