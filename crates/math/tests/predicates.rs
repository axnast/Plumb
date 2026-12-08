//! Public-API property tests for the exact predicates.
//!
//! An independent BigInt oracle (see `support/oracle.rs`) computes the same
//! determinant exactly, so these tests catch both filter-bound mistakes and
//! expansion-arithmetic bugs.

#[path = "support/oracle.rs"]
mod oracle;

use plumb_math::{
    Sign, Vec2, Vec3, incircle, incircle_detailed, insphere, insphere_detailed, orient2d,
    orient2d_detailed, orient3d, orient3d_detailed,
};
use proptest::prelude::*;

/// A finite normal value in the supported range: exponent bits 1014..=1045
/// are roughly `2^-9 … 2^23`, safely inside `1e-3 … 1e7`.
fn coordinate() -> impl Strategy<Value = f64> {
    (any::<bool>(), 1014_u32..=1045, any::<u64>()).prop_map(|(negative, exponent, mantissa)| {
        let sign = if negative { 1_u64 } else { 0_u64 };
        let bits = (sign << 63) | (u64::from(exponent) << 52) | (mantissa & ((1_u64 << 52) - 1));
        f64::from_bits(bits)
    })
}

fn array<const N: usize>() -> impl Strategy<Value = [f64; N]> {
    prop::collection::vec(coordinate(), N).prop_map(|values| {
        let mut array = [0.0; N];
        array.copy_from_slice(&values);
        array
    })
}

fn point2(values: [f64; 6], index: usize) -> (f64, f64) {
    (values[index * 2], values[index * 2 + 1])
}

fn point3(values: [f64; 15], index: usize) -> [f64; 3] {
    [
        values[index * 3],
        values[index * 3 + 1],
        values[index * 3 + 2],
    ]
}

fn vec2(point: (f64, f64)) -> Vec2 {
    Vec2::new(point.0, point.1)
}

fn vec3(point: [f64; 3]) -> Vec3 {
    Vec3::new(point[0], point[1], point[2])
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(512))]

    #[test]
    fn orient2d_agrees_with_bigint(values in array::<6>()) {
        let a = point2(values, 0);
        let b = point2(values, 1);
        let c = point2(values, 2);
        let expected = oracle::orient2d(a, b, c);
        prop_assert_eq!(orient2d(vec2(a), vec2(b), vec2(c)).as_i8(), expected);
    }

    #[test]
    fn orient3d_agrees_with_bigint(values in array::<12>()) {
        let a = [values[0], values[1], values[2]];
        let b = [values[3], values[4], values[5]];
        let c = [values[6], values[7], values[8]];
        let d = [values[9], values[10], values[11]];
        let expected = oracle::orient3d(a, b, c, d);
        prop_assert_eq!(
            orient3d(vec3(a), vec3(b), vec3(c), vec3(d)).as_i8(),
            expected
        );
    }

    #[test]
    fn incircle_agrees_with_bigint(values in array::<8>()) {
        let a = (values[0], values[1]);
        let b = (values[2], values[3]);
        let c = (values[4], values[5]);
        let d = (values[6], values[7]);
        let expected = oracle::incircle(a, b, c, d);
        prop_assert_eq!(incircle(vec2(a), vec2(b), vec2(c), vec2(d)).as_i8(), expected);
    }

    #[test]
    fn insphere_agrees_with_bigint(values in array::<15>()) {
        let a = point3(values, 0);
        let b = point3(values, 1);
        let c = point3(values, 2);
        let d = point3(values, 3);
        let e = point3(values, 4);
        let expected = oracle::insphere(a, b, c, d, e);
        prop_assert_eq!(
            insphere(vec3(a), vec3(b), vec3(c), vec3(d), vec3(e)).as_i8(),
            expected
        );
    }
}

/// Deterministic pseudo-random stream for the fallback-rate check.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn coordinate(&mut self) -> f64 {
        // 53 random bits mapped to [-1e7, 1e7].
        let unit = (self.next_u64() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0);
        (unit * 2.0 - 1.0) * 10_000_000.0
    }
}

#[test]
fn random_fallback_rate_is_below_the_gate() {
    const PER_PREDICATE: usize = 100_000;
    const THRESHOLD: f64 = 0.001; // protocol: < 0.001 on random input
    let mut rng = SplitMix64(0x5EED_1234_ABCD_0001);

    let mut orient2d_fallbacks = 0;
    let mut orient3d_fallbacks = 0;
    let mut incircle_fallbacks = 0;
    let mut insphere_fallbacks = 0;

    for _ in 0..PER_PREDICATE {
        let a = Vec2::new(rng.coordinate(), rng.coordinate());
        let b = Vec2::new(rng.coordinate(), rng.coordinate());
        let c = Vec2::new(rng.coordinate(), rng.coordinate());
        let d = Vec2::new(rng.coordinate(), rng.coordinate());
        orient2d_fallbacks += usize::from(orient2d_detailed(a, b, c).exact);
        incircle_fallbacks += usize::from(incircle_detailed(a, b, c, d).exact);

        let a3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let b3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let c3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let d3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        let e3 = Vec3::new(rng.coordinate(), rng.coordinate(), rng.coordinate());
        orient3d_fallbacks += usize::from(orient3d_detailed(a3, b3, c3, d3).exact);
        insphere_fallbacks += usize::from(insphere_detailed(a3, b3, c3, d3, e3).exact);
    }

    let total = PER_PREDICATE as f64;
    for (name, fallbacks) in [
        ("orient2d", orient2d_fallbacks),
        ("orient3d", orient3d_fallbacks),
        ("incircle", incircle_fallbacks),
        ("insphere", insphere_fallbacks),
    ] {
        let rate = fallbacks as f64 / total;
        assert!(
            rate < THRESHOLD,
            "{name} fallback rate {rate} exceeds {THRESHOLD}"
        );
    }
}

#[test]
fn degenerate_input_forces_the_exact_path() {
    let a = Vec2::new(0.0, 0.0);
    let b = Vec2::new(1.0, 0.0);
    let c = Vec2::new(2.0, 0.0);
    let result = orient2d_detailed(a, b, c);
    assert!(result.exact);
    assert_eq!(result.sign, Sign::Zero);
}
