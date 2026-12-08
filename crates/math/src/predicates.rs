//! Exact-sign geometric predicates.
//!
//! Topology decisions must never depend on a tolerance. These predicates return
//! the exact sign of a determinant of the input `f64` values: the floating-point
//! filter is only an optimisation, and the fallback expands the same expression
//! with error-free transformations, so no epsilon appears anywhere.
//!
//! # Conventions
//!
//! * [`orient2d`] is positive when `a → b → c` turns counter-clockwise.
//! * [`orient3d`] is positive when `d` is below the plane `a → b → c` (the
//!   right-hand normal points towards the negative side).
//! * [`incircle`] is positive when `d` is inside the circle through `a`, `b`, `c`
//!   and those three points are counter-clockwise.
//! * [`insphere`] is positive when `e` is inside the sphere through `a`, `b`, `c`,
//!   `d` and those four points have positive [`orient3d`].
//!
//! A zero determinant is reported as [`Sign::Zero`], never as a tolerance band.
//!
//! Inputs must be finite and inside the kernel's supported coordinate range
//! (`1e-3 … 1e7` mm, see `docs/TOLERANCE.md`). Inside that range no intermediate
//! product of the expansion path underflows or overflows, which is what makes
//! the fallback exact. Non-finite or out-of-range values are a caller bug.
//!
//! The `*_detailed` variants report whether the exact fallback was used; the
//! evaluation protocol uses that to measure the fallback rate.

use crate::vec::{Vec2, Vec3};

/// The exact sign of a determinant.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(i8)]
pub enum Sign {
    /// Strictly negative.
    Negative = -1,
    /// Exactly zero.
    Zero = 0,
    /// Strictly positive.
    Positive = 1,
}

impl Sign {
    /// The sign of a floating-point value. `NaN` and `-0.0` map to zero.
    #[must_use]
    pub const fn of_f64(value: f64) -> Self {
        if value > 0.0 {
            Self::Positive
        } else if value < 0.0 {
            Self::Negative
        } else {
            Self::Zero
        }
    }

    /// The sign as `-1`, `0` or `1`.
    #[must_use]
    pub const fn as_i8(self) -> i8 {
        self as i8
    }

    /// The opposite sign.
    #[must_use]
    pub const fn reversed(self) -> Self {
        match self {
            Self::Negative => Self::Positive,
            Self::Positive => Self::Negative,
            Self::Zero => Self::Zero,
        }
    }

    /// Whether the determinant is exactly zero.
    #[must_use]
    pub const fn is_zero(self) -> bool {
        matches!(self, Self::Zero)
    }
}

impl std::ops::Neg for Sign {
    type Output = Self;

    fn neg(self) -> Self::Output {
        self.reversed()
    }
}

/// An exact sign plus whether the floating-point filter had to fall back.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PredicateResult {
    /// The exact sign.
    pub sign: Sign,
    /// `true` when the error-free expansion path computed the sign.
    pub exact: bool,
}

// `f64::EPSILON` is the unit roundoff times two; the safety factors below are
// therefore twice the usual `u = 2^-53` bounds. They bound the evaluation error,
// they are not geometric tolerances.
const FILTER_UNIT: f64 = f64::EPSILON; // numeric-const: floating-point filter bound

const ORIENT2D_FILTER: f64 = 16.0 * FILTER_UNIT;
const ORIENT3D_FILTER: f64 = 64.0 * FILTER_UNIT;
const INCIRCLE_FILTER: f64 = 256.0 * FILTER_UNIT;
const INSPHERE_FILTER: f64 = 1024.0 * FILTER_UNIT;

fn decide(det: f64, permanent: f64, factor: f64, exact: impl FnOnce() -> Sign) -> PredicateResult {
    if det.is_finite() && permanent.is_finite() && det.abs() > factor * permanent {
        PredicateResult {
            sign: Sign::of_f64(det),
            exact: false,
        }
    } else {
        PredicateResult {
            sign: exact(),
            exact: true,
        }
    }
}

/// Exact orientation of `c` relative to the directed line `a → b`.
#[must_use]
pub fn orient2d(a: Vec2, b: Vec2, c: Vec2) -> Sign {
    orient2d_detailed(a, b, c).sign
}

/// [`orient2d`] with the fallback flag.
#[must_use]
pub fn orient2d_detailed(a: Vec2, b: Vec2, c: Vec2) -> PredicateResult {
    let acx = a.x - c.x;
    let bcx = b.x - c.x;
    let acy = a.y - c.y;
    let bcy = b.y - c.y;
    let det = acx * bcy - acy * bcx;
    let permanent = acx.abs() * bcy.abs() + acy.abs() * bcx.abs();
    decide(det, permanent, ORIENT2D_FILTER, || orient2d_exact(a, b, c))
}

/// Exact orientation of `d` relative to the oriented plane `a → b → c`.
#[must_use]
pub fn orient3d(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> Sign {
    orient3d_detailed(a, b, c, d).sign
}

/// [`orient3d`] with the fallback flag.
#[must_use]
pub fn orient3d_detailed(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> PredicateResult {
    let matrix = [
        [a.x - d.x, a.y - d.y, a.z - d.z],
        [b.x - d.x, b.y - d.y, b.z - d.z],
        [c.x - d.x, c.y - d.y, c.z - d.z],
    ];
    let det = det3_f64(matrix);
    let permanent = permanent3(matrix);
    decide(det, permanent, ORIENT3D_FILTER, || {
        orient3d_exact(a, b, c, d)
    })
}

/// Exact in-circle test for `d` and the counter-clockwise triangle `a, b, c`.
#[must_use]
pub fn incircle(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> Sign {
    incircle_detailed(a, b, c, d).sign
}

/// [`incircle`] with the fallback flag.
#[must_use]
pub fn incircle_detailed(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> PredicateResult {
    let adx = a.x - d.x;
    let ady = a.y - d.y;
    let bdx = b.x - d.x;
    let bdy = b.y - d.y;
    let cdx = c.x - d.x;
    let cdy = c.y - d.y;
    let matrix = [
        [adx, ady, lift2_f64(adx, ady)],
        [bdx, bdy, lift2_f64(bdx, bdy)],
        [cdx, cdy, lift2_f64(cdx, cdy)],
    ];
    let det = det3_f64(matrix);
    let permanent = permanent3(matrix);
    decide(det, permanent, INCIRCLE_FILTER, || {
        incircle_exact(a, b, c, d)
    })
}

/// Exact in-sphere test for `e` and the positively oriented tetrahedron `a, b, c, d`.
#[must_use]
pub fn insphere(a: Vec3, b: Vec3, c: Vec3, d: Vec3, e: Vec3) -> Sign {
    insphere_detailed(a, b, c, d, e).sign
}

/// [`insphere`] with the fallback flag.
#[must_use]
pub fn insphere_detailed(a: Vec3, b: Vec3, c: Vec3, d: Vec3, e: Vec3) -> PredicateResult {
    let adx = a.x - e.x;
    let ady = a.y - e.y;
    let adz = a.z - e.z;
    let bdx = b.x - e.x;
    let bdy = b.y - e.y;
    let bdz = b.z - e.z;
    let cdx = c.x - e.x;
    let cdy = c.y - e.y;
    let cdz = c.z - e.z;
    let ddx = d.x - e.x;
    let ddy = d.y - e.y;
    let ddz = d.z - e.z;
    let matrix = [
        [adx, ady, adz, lift3_f64(adx, ady, adz)],
        [bdx, bdy, bdz, lift3_f64(bdx, bdy, bdz)],
        [cdx, cdy, cdz, lift3_f64(cdx, cdy, cdz)],
        [ddx, ddy, ddz, lift3_f64(ddx, ddy, ddz)],
    ];
    let det = det4_f64(matrix);
    let permanent = permanent4(matrix);
    decide(det, permanent, INSPHERE_FILTER, || {
        insphere_exact(a, b, c, d, e)
    })
}

fn lift2_f64(dx: f64, dy: f64) -> f64 {
    dx * dx + dy * dy
}

fn lift3_f64(dx: f64, dy: f64, dz: f64) -> f64 {
    dx * dx + dy * dy + dz * dz
}

fn det3_f64(m: [[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn permanent3(m: [[f64; 3]; 3]) -> f64 {
    m[0][0].abs() * (m[1][1].abs() * m[2][2].abs() + m[1][2].abs() * m[2][1].abs())
        + m[0][1].abs() * (m[1][0].abs() * m[2][2].abs() + m[1][2].abs() * m[2][0].abs())
        + m[0][2].abs() * (m[1][0].abs() * m[2][1].abs() + m[1][1].abs() * m[2][0].abs())
}

fn minor3_f64(m: [[f64; 4]; 4], skip: usize) -> [[f64; 3]; 3] {
    let columns = match skip {
        0 => [1, 2, 3],
        1 => [0, 2, 3],
        2 => [0, 1, 3],
        _ => [0, 1, 2],
    };
    [
        [m[1][columns[0]], m[1][columns[1]], m[1][columns[2]]],
        [m[2][columns[0]], m[2][columns[1]], m[2][columns[2]]],
        [m[3][columns[0]], m[3][columns[1]], m[3][columns[2]]],
    ]
}

fn det4_f64(m: [[f64; 4]; 4]) -> f64 {
    let mut det = 0.0;
    for column in 0..4 {
        let term = m[0][column] * det3_f64(minor3_f64(m, column));
        if column % 2 == 0 {
            det += term;
        } else {
            det -= term;
        }
    }
    det
}

fn permanent4(m: [[f64; 4]; 4]) -> f64 {
    let mut permanent = 0.0;
    for column in 0..4 {
        permanent += m[0][column].abs() * permanent3(minor3_f64(m, column));
    }
    permanent
}

// ---------------------------------------------------------------------------
// Error-free expansion fallback
//
// An expansion is a non-overlapping, increasing-magnitude list of `f64`
// components whose exact sum is the represented value. These routines follow
// Shewchuk's error-free transformations; the result is exact for finite inputs
// in the supported range.
// ---------------------------------------------------------------------------

type Expansion = Vec<f64>;

const SPLITTER: f64 = 134_217_729.0; // 2^27 + 1

fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let b_virtual = sum - a;
    let a_virtual = sum - b_virtual;
    let b_error = b - b_virtual;
    let a_error = a - a_virtual;
    (sum, a_error + b_error)
}

fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let diff = a - b;
    let b_virtual = a - diff;
    let a_virtual = diff + b_virtual;
    let b_error = b_virtual - b;
    let a_error = a - a_virtual;
    (diff, a_error + b_error)
}

fn split(a: f64) -> (f64, f64) {
    let c = SPLITTER * a;
    let a_big = c - a;
    let a_high = c - a_big;
    let a_low = a - a_high;
    (a_high, a_low)
}

fn two_product(a: f64, b: f64) -> (f64, f64) {
    let product = a * b;
    let (a_high, a_low) = split(a);
    let (b_high, b_low) = split(b);
    let error = a_low * b_low - ((product - a_high * b_high) - a_low * b_high - a_high * b_low);
    (product, error)
}

fn push_component(expansion: &mut Expansion, value: f64) {
    if value != 0.0 {
        expansion.push(value);
    }
}

fn grow(expansion: &[f64], scalar: f64) -> Expansion {
    let mut result = Expansion::with_capacity(expansion.len() + 1);
    let mut sum = scalar;
    for &component in expansion {
        let (next, error) = two_sum(sum, component);
        sum = next;
        push_component(&mut result, error);
    }
    push_component(&mut result, sum);
    result
}

fn add(a: &[f64], b: &[f64]) -> Expansion {
    let mut result = a.to_vec();
    for &component in b {
        result = grow(&result, component);
    }
    result
}

fn sub(a: &[f64], b: &[f64]) -> Expansion {
    let negated: Expansion = b.iter().map(|&value| -value).collect();
    add(a, &negated)
}

fn mul(a: &[f64], b: &[f64]) -> Expansion {
    let mut result = Expansion::new();
    for &left in a {
        for &right in b {
            let (product, error) = two_product(left, right);
            result = grow(&result, error);
            result = grow(&result, product);
        }
    }
    result
}

fn difference(a: f64, b: f64) -> Expansion {
    let (head, tail) = two_diff(a, b);
    let mut expansion = Expansion::with_capacity(2);
    push_component(&mut expansion, tail);
    push_component(&mut expansion, head);
    expansion
}

fn sign_of(expansion: &[f64]) -> Sign {
    for &component in expansion.iter().rev() {
        if component > 0.0 {
            return Sign::Positive;
        }
        if component < 0.0 {
            return Sign::Negative;
        }
    }
    Sign::Zero
}

fn det2(a: &[f64], b: &[f64], c: &[f64], d: &[f64]) -> Expansion {
    sub(&mul(a, d), &mul(b, c))
}

fn det3(m: &[[Expansion; 3]; 3]) -> Expansion {
    let c00 = det2(&m[1][1], &m[1][2], &m[2][1], &m[2][2]);
    let c01 = det2(&m[1][0], &m[1][2], &m[2][0], &m[2][2]);
    let c02 = det2(&m[1][0], &m[1][1], &m[2][0], &m[2][1]);
    let t0 = mul(&m[0][0], &c00);
    let t1 = mul(&m[0][1], &c01);
    let t2 = mul(&m[0][2], &c02);
    add(&sub(&t0, &t1), &t2)
}

fn minor3(m: &[[Expansion; 4]; 4], skip: usize) -> [[Expansion; 3]; 3] {
    let columns = match skip {
        0 => [1, 2, 3],
        1 => [0, 2, 3],
        2 => [0, 1, 3],
        _ => [0, 1, 2],
    };
    [
        [
            m[1][columns[0]].clone(),
            m[1][columns[1]].clone(),
            m[1][columns[2]].clone(),
        ],
        [
            m[2][columns[0]].clone(),
            m[2][columns[1]].clone(),
            m[2][columns[2]].clone(),
        ],
        [
            m[3][columns[0]].clone(),
            m[3][columns[1]].clone(),
            m[3][columns[2]].clone(),
        ],
    ]
}

fn det4(m: &[[Expansion; 4]; 4]) -> Expansion {
    let mut det = Expansion::new();
    for column in 0..4 {
        let term = mul(&m[0][column], &det3(&minor3(m, column)));
        det = if column % 2 == 0 {
            add(&det, &term)
        } else {
            sub(&det, &term)
        };
    }
    det
}

fn lift2(dx: &[f64], dy: &[f64]) -> Expansion {
    add(&mul(dx, dx), &mul(dy, dy))
}

fn lift3(dx: &[f64], dy: &[f64], dz: &[f64]) -> Expansion {
    add(&add(&mul(dx, dx), &mul(dy, dy)), &mul(dz, dz))
}

fn orient2d_exact(a: Vec2, b: Vec2, c: Vec2) -> Sign {
    let acx = difference(a.x, c.x);
    let acy = difference(a.y, c.y);
    let bcx = difference(b.x, c.x);
    let bcy = difference(b.y, c.y);
    sign_of(&sub(&mul(&acx, &bcy), &mul(&acy, &bcx)))
}

fn orient3d_exact(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> Sign {
    let matrix = [
        [
            difference(a.x, d.x),
            difference(a.y, d.y),
            difference(a.z, d.z),
        ],
        [
            difference(b.x, d.x),
            difference(b.y, d.y),
            difference(b.z, d.z),
        ],
        [
            difference(c.x, d.x),
            difference(c.y, d.y),
            difference(c.z, d.z),
        ],
    ];
    sign_of(&det3(&matrix))
}

fn incircle_exact(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> Sign {
    let adx = difference(a.x, d.x);
    let ady = difference(a.y, d.y);
    let bdx = difference(b.x, d.x);
    let bdy = difference(b.y, d.y);
    let cdx = difference(c.x, d.x);
    let cdy = difference(c.y, d.y);
    let a_lift = lift2(&adx, &ady);
    let b_lift = lift2(&bdx, &bdy);
    let c_lift = lift2(&cdx, &cdy);
    let matrix = [[adx, ady, a_lift], [bdx, bdy, b_lift], [cdx, cdy, c_lift]];
    sign_of(&det3(&matrix))
}

fn insphere_exact(a: Vec3, b: Vec3, c: Vec3, d: Vec3, e: Vec3) -> Sign {
    let adx = difference(a.x, e.x);
    let ady = difference(a.y, e.y);
    let adz = difference(a.z, e.z);
    let bdx = difference(b.x, e.x);
    let bdy = difference(b.y, e.y);
    let bdz = difference(b.z, e.z);
    let cdx = difference(c.x, e.x);
    let cdy = difference(c.y, e.y);
    let cdz = difference(c.z, e.z);
    let ddx = difference(d.x, e.x);
    let ddy = difference(d.y, e.y);
    let ddz = difference(d.z, e.z);
    let a_lift = lift3(&adx, &ady, &adz);
    let b_lift = lift3(&bdx, &bdy, &bdz);
    let c_lift = lift3(&cdx, &cdy, &cdz);
    let d_lift = lift3(&ddx, &ddy, &ddz);
    let matrix = [
        [adx, ady, adz, a_lift],
        [bdx, bdy, bdz, b_lift],
        [cdx, cdy, cdz, c_lift],
        [ddx, ddy, ddz, d_lift],
    ];
    sign_of(&det4(&matrix))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::oracle;
    use proptest::prelude::*;

    fn p2(x: f64, y: f64) -> Vec2 {
        Vec2::new(x, y)
    }

    fn p3(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    /// A finite normal value in the supported range: exponent bits 1014..=1045
    /// are roughly `2^-9 … 2^23`, safely inside `1e-3 … 1e7`.
    fn coordinate() -> impl Strategy<Value = f64> {
        (any::<bool>(), 1014_u32..=1045, any::<u64>()).prop_map(|(negative, exponent, mantissa)| {
            let sign = if negative { 1_u64 } else { 0_u64 };
            let bits =
                (sign << 63) | (u64::from(exponent) << 52) | (mantissa & ((1_u64 << 52) - 1));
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

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(256))]

        #[test]
        fn exact_orient2d_matches_oracle(values in array::<6>()) {
            let a = (values[0], values[1]);
            let b = (values[2], values[3]);
            let c = (values[4], values[5]);
            prop_assert_eq!(
                orient2d_exact(p2(a.0, a.1), p2(b.0, b.1), p2(c.0, c.1)).as_i8(),
                oracle::orient2d(a, b, c)
            );
        }

        #[test]
        fn exact_orient3d_matches_oracle(values in array::<12>()) {
            let a = [values[0], values[1], values[2]];
            let b = [values[3], values[4], values[5]];
            let c = [values[6], values[7], values[8]];
            let d = [values[9], values[10], values[11]];
            prop_assert_eq!(
                orient3d_exact(p3(a[0], a[1], a[2]), p3(b[0], b[1], b[2]), p3(c[0], c[1], c[2]), p3(d[0], d[1], d[2])).as_i8(),
                oracle::orient3d(a, b, c, d)
            );
        }

        #[test]
        fn exact_incircle_matches_oracle(values in array::<8>()) {
            let a = (values[0], values[1]);
            let b = (values[2], values[3]);
            let c = (values[4], values[5]);
            let d = (values[6], values[7]);
            prop_assert_eq!(
                incircle_exact(p2(a.0, a.1), p2(b.0, b.1), p2(c.0, c.1), p2(d.0, d.1)).as_i8(),
                oracle::incircle(a, b, c, d)
            );
        }

        #[test]
        fn exact_insphere_matches_oracle(values in array::<15>()) {
            let a = [values[0], values[1], values[2]];
            let b = [values[3], values[4], values[5]];
            let c = [values[6], values[7], values[8]];
            let d = [values[9], values[10], values[11]];
            let e = [values[12], values[13], values[14]];
            prop_assert_eq!(
                insphere_exact(
                    p3(a[0], a[1], a[2]),
                    p3(b[0], b[1], b[2]),
                    p3(c[0], c[1], c[2]),
                    p3(d[0], d[1], d[2]),
                    p3(e[0], e[1], e[2]),
                ).as_i8(),
                oracle::insphere(a, b, c, d, e)
            );
        }

        #[test]
        fn exact_orient2d_handles_near_collinear(
            values in array::<4>(),
            exponent in 30_u32..=80,
            positive in any::<bool>(),
        ) {
            let a = (values[0], values[1]);
            let b = (values[2], values[3]);
            let epsilon = 2_f64.powi(-(exponent as i32)) * if positive { 1.0 } else { -1.0 };
            let mid = ((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0);
            let c = (
                mid.0 + (b.1 - a.1) * epsilon,
                mid.1 - (b.0 - a.0) * epsilon,
            );
            prop_assert_eq!(
                orient2d_exact(p2(a.0, a.1), p2(b.0, b.1), p2(c.0, c.1)).as_i8(),
                oracle::orient2d(a, b, c)
            );
        }

        #[test]
        fn exact_incircle_handles_near_cocircular(
            exponent in 30_u32..=70,
            x_positive in any::<bool>(),
            y_positive in any::<bool>(),
        ) {
            let epsilon = 2_f64.powi(-(exponent as i32));
            let dx = if x_positive { epsilon } else { -epsilon };
            let dy = if y_positive { epsilon } else { -epsilon };
            let a = (0.0, 0.0);
            let b = (1.0, 0.0);
            let c = (0.0, 1.0);
            let d = (1.0 + dx, 1.0 + dy);
            prop_assert_eq!(
                incircle_exact(p2(a.0, a.1), p2(b.0, b.1), p2(c.0, c.1), p2(d.0, d.1)).as_i8(),
                oracle::incircle(a, b, c, d)
            );
        }

        #[test]
        fn exact_insphere_handles_near_cospherical(
            exponent in 30_u32..=70,
            x_positive in any::<bool>(),
            y_positive in any::<bool>(),
            z_positive in any::<bool>(),
        ) {
            let epsilon = 2_f64.powi(-(exponent as i32));
            let dx = if x_positive { epsilon } else { -epsilon };
            let dy = if y_positive { epsilon } else { -epsilon };
            let dz = if z_positive { epsilon } else { -epsilon };
            let a = [1.0, 0.0, 0.0];
            let b = [0.0, 1.0, 0.0];
            let c = [0.0, 0.0, 1.0];
            let d = [0.0, 0.0, 0.0];
            let e = [1.0 + dx, 1.0 + dy, 1.0 + dz];
            prop_assert_eq!(
                insphere_exact(
                    p3(a[0], a[1], a[2]),
                    p3(b[0], b[1], b[2]),
                    p3(c[0], c[1], c[2]),
                    p3(d[0], d[1], d[2]),
                    p3(e[0], e[1], e[2]),
                ).as_i8(),
                oracle::insphere(a, b, c, d, e)
            );
        }
    }

    #[test]
    fn sign_basics() {
        assert_eq!(Sign::of_f64(1.0), Sign::Positive);
        assert_eq!(Sign::of_f64(-1.0), Sign::Negative);
        assert_eq!(Sign::of_f64(0.0), Sign::Zero);
        assert_eq!(Sign::of_f64(-0.0), Sign::Zero);
        assert_eq!(Sign::of_f64(f64::NAN), Sign::Zero);
        assert_eq!(Sign::Positive.as_i8(), 1);
        assert_eq!(-Sign::Negative, Sign::Positive);
    }

    #[test]
    fn orient2d_known_values() {
        let a = p2(0.0, 0.0);
        let b = p2(1.0, 0.0);
        assert_eq!(orient2d(a, b, p2(0.0, 1.0)), Sign::Positive);
        assert_eq!(orient2d(a, b, p2(0.0, -1.0)), Sign::Negative);
        assert_eq!(orient2d(a, b, p2(2.0, 0.0)), Sign::Zero);
    }

    #[test]
    fn orient3d_known_values() {
        let a = p3(1.0, 0.0, 0.0);
        let b = p3(0.0, 1.0, 0.0);
        let c = p3(0.0, 0.0, 1.0);
        assert_eq!(orient3d(a, b, c, p3(0.0, 0.0, 0.0)), Sign::Positive);
        assert_eq!(orient3d(a, b, c, p3(1.0, 1.0, 1.0)), Sign::Negative);
        assert_eq!(orient3d(a, b, c, p3(1.0, 1.0, -1.0)), Sign::Zero);
    }

    #[test]
    fn incircle_known_values() {
        let a = p2(0.0, 0.0);
        let b = p2(1.0, 0.0);
        let c = p2(0.0, 1.0);
        assert_eq!(incircle(a, b, c, p2(0.5, 0.5)), Sign::Positive);
        assert_eq!(incircle(a, b, c, p2(1.0, 1.0)), Sign::Zero);
        assert_eq!(incircle(a, b, c, p2(2.0, 2.0)), Sign::Negative);
    }

    #[test]
    fn insphere_known_values() {
        let a = p3(1.0, 0.0, 0.0);
        let b = p3(0.0, 1.0, 0.0);
        let c = p3(0.0, 0.0, 1.0);
        let d = p3(0.0, 0.0, 0.0);
        assert_eq!(insphere(a, b, c, d, p3(0.5, 0.5, 0.5)), Sign::Positive);
        assert_eq!(insphere(a, b, c, d, p3(1.0, 1.0, 1.0)), Sign::Zero);
        assert_eq!(insphere(a, b, c, d, p3(2.0, 2.0, 2.0)), Sign::Negative);
    }

    #[test]
    fn degenerate_cases_fall_back_and_return_zero() {
        let cases = [
            (
                orient2d_detailed(p2(0.0, 0.0), p2(1.0, 0.0), p2(2.0, 0.0)),
                Sign::Zero,
            ),
            (
                orient3d_detailed(
                    p3(0.0, 0.0, 0.0),
                    p3(1.0, 0.0, 0.0),
                    p3(0.0, 1.0, 0.0),
                    p3(0.25, 0.25, 0.0),
                ),
                Sign::Zero,
            ),
            (
                incircle_detailed(p2(0.0, 0.0), p2(1.0, 0.0), p2(0.0, 1.0), p2(1.0, 1.0)),
                Sign::Zero,
            ),
            (
                insphere_detailed(
                    p3(1.0, 0.0, 0.0),
                    p3(0.0, 1.0, 0.0),
                    p3(0.0, 0.0, 1.0),
                    p3(0.0, 0.0, 0.0),
                    p3(1.0, 1.0, 1.0),
                ),
                Sign::Zero,
            ),
        ];
        for (result, expected) in cases {
            assert!(result.exact, "expected the exact path for {result:?}");
            assert_eq!(result.sign, expected);
        }
    }

    #[test]
    fn exact_path_preserves_sign_of_tiny_determinants() {
        // The determinant is +2^-1074; only the expansion path can see it.
        let a = p2(0.0, 0.0);
        let b = p2(1.0, 1.0);
        let c = p2(0.5, 0.5 + f64::EPSILON);
        assert_eq!(orient2d_exact(a, b, c), Sign::Positive);
        assert_eq!(orient2d(a, b, c), Sign::Positive);
    }
}
