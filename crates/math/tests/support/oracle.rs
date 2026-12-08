//! Independent exact oracle for predicate tests, built on arbitrary-precision
//! integers. Each `f64` is decomposed into an exact integer times a power of
//! two, then the determinant is evaluated over `BigInt`.
//!
//! This file is not a test target; it is included with `#[path]` by the unit
//! tests, the integration tests and the evaluation example.

use num_bigint::BigInt;
use num_traits::Zero;

type Int = BigInt;

fn decompose(value: f64) -> (Int, i32) {
    debug_assert!(value.is_finite());
    let bits = value.to_bits();
    let negative = (bits >> 63) != 0;
    let exponent_bits = ((bits >> 52) & 0x7ff) as i32;
    let fraction = bits & ((1_u64 << 52) - 1);
    let (mantissa, exponent) = if exponent_bits == 0 {
        (fraction, -1074)
    } else {
        (fraction | (1_u64 << 52), exponent_bits - 1075)
    };
    let mut integer = Int::from(mantissa);
    if negative {
        integer = -integer;
    }
    (integer, exponent)
}

/// Convert all values to integers sharing the smallest power-of-two exponent.
fn fixed(values: &[f64]) -> Vec<Int> {
    let parts: Vec<(Int, i32)> = values.iter().map(|&value| decompose(value)).collect();
    let minimum = parts
        .iter()
        .map(|(_, exponent)| *exponent)
        .min()
        .unwrap_or(0);
    parts
        .iter()
        .map(|(mantissa, exponent)| mantissa.clone() << (exponent - minimum) as u32)
        .collect()
}

fn sign(value: &Int) -> i8 {
    if value.is_zero() {
        0
    } else if value > &Int::zero() {
        1
    } else {
        -1
    }
}

fn determinant(matrix: &[Vec<Int>]) -> Int {
    if matrix.len() == 1 {
        return matrix[0][0].clone();
    }
    let mut total = Int::zero();
    for column in 0..matrix.len() {
        let minor: Vec<Vec<Int>> = matrix[1..]
            .iter()
            .map(|row| {
                row.iter()
                    .enumerate()
                    .filter(|(index, _)| *index != column)
                    .map(|(_, value)| value.clone())
                    .collect()
            })
            .collect();
        let term = &matrix[0][column] * determinant(&minor);
        if column % 2 == 0 {
            total += term;
        } else {
            total -= term;
        }
    }
    total
}

/// Exact `orient2d` sign, matching `plumb_math::orient2d`.
pub fn orient2d(a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> i8 {
    let v = fixed(&[a.0, a.1, b.0, b.1, c.0, c.1]);
    let acx = &v[0] - &v[4];
    let acy = &v[1] - &v[5];
    let bcx = &v[2] - &v[4];
    let bcy = &v[3] - &v[5];
    sign(&(&acx * &bcy - &acy * &bcx))
}

/// Exact `orient3d` sign, matching `plumb_math::orient3d`.
pub fn orient3d(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> i8 {
    let v = fixed(&[
        a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2], d[0], d[1], d[2],
    ]);
    let matrix = vec![
        vec![&v[0] - &v[9], &v[1] - &v[10], &v[2] - &v[11]],
        vec![&v[3] - &v[9], &v[4] - &v[10], &v[5] - &v[11]],
        vec![&v[6] - &v[9], &v[7] - &v[10], &v[8] - &v[11]],
    ];
    sign(&determinant(&matrix))
}

/// Exact `incircle` sign, matching `plumb_math::incircle`.
pub fn incircle(a: (f64, f64), b: (f64, f64), c: (f64, f64), d: (f64, f64)) -> i8 {
    let v = fixed(&[a.0, a.1, b.0, b.1, c.0, c.1, d.0, d.1]);
    let adx = &v[0] - &v[6];
    let ady = &v[1] - &v[7];
    let bdx = &v[2] - &v[6];
    let bdy = &v[3] - &v[7];
    let cdx = &v[4] - &v[6];
    let cdy = &v[5] - &v[7];
    let alift = &adx * &adx + &ady * &ady;
    let blift = &bdx * &bdx + &bdy * &bdy;
    let clift = &cdx * &cdx + &cdy * &cdy;
    let matrix = vec![
        vec![adx, ady, alift],
        vec![bdx, bdy, blift],
        vec![cdx, cdy, clift],
    ];
    sign(&determinant(&matrix))
}

/// Exact `insphere` sign, matching `plumb_math::insphere`.
pub fn insphere(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3], e: [f64; 3]) -> i8 {
    let v = fixed(&[
        a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2], d[0], d[1], d[2], e[0], e[1], e[2],
    ]);
    let mut rows = Vec::with_capacity(4);
    for base in [0, 3, 6, 9] {
        let dx = &v[base] - &v[12];
        let dy = &v[base + 1] - &v[13];
        let dz = &v[base + 2] - &v[14];
        let lift = &dx * &dx + &dy * &dy + &dz * &dz;
        rows.push(vec![dx, dy, dz, lift]);
    }
    sign(&determinant(&rows))
}
