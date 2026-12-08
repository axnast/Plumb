//! Shared property-test strategies for the Plumb workspace.

#![forbid(unsafe_code)]

use plumb_math::Vec3;
use proptest::prelude::*;

/// A coordinate in a realistic CAD range (millimetres).
pub fn coord() -> impl Strategy<Value = f64> {
    -1000.0..1000.0f64
}

/// A finite 3D vector with components roughly in `[-1000, 1000]`.
pub fn vec3() -> impl Strategy<Value = Vec3> {
    (coord(), coord(), coord()).prop_map(|(x, y, z)| Vec3::new(x, y, z))
}

/// A vector with a small magnitude, useful for perturbations.
pub fn small_vec3() -> impl Strategy<Value = Vec3> {
    (-1e-3..1e-3f64, -1e-3..1e-3f64, -1e-3..1e-3f64).prop_map(|(x, y, z)| Vec3::new(x, y, z))
}

/// Three points that are almost collinear: `c = a + t(b - a) + noise`.
pub fn near_collinear_triple() -> impl Strategy<Value = (Vec3, Vec3, Vec3)> {
    (vec3(), vec3(), 0.0..1.0f64, small_vec3()).prop_map(|(a, b, t, noise)| {
        let c = a + (b - a) * t + noise;
        (a, b, c)
    })
}

/// A unit direction, or `None` for the zero vector.
pub fn unit_vec3() -> impl Strategy<Value = Vec3> {
    vec3().prop_map(|v| v.normalized().unwrap_or(Vec3::X))
}

#[cfg(test)]
mod tests {
    use super::*;

    proptest! {
        #[test]
        fn generated_vectors_are_finite(v in vec3()) {
            prop_assert!(v.is_finite());
        }

        #[test]
        fn near_collinear_triple_is_almost_collinear(
            (a, b, c) in near_collinear_triple()
        ) {
            let ab = b - a;
            let ac = c - a;
            let scale = ab.length().max(1.0);
            prop_assert!(ab.cross(ac).length() <= scale * 2e-3);
        }
    }
}
