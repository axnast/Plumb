//! Plumb math: `f64` linear algebra, transforms, exact predicates, and the
//! tolerance policy.
//!
//! The predicates in [`predicates`] never take a tolerance: they return the
//! exact sign of a determinant and decide topology. The tolerance policy in
//! [`tol`] only classifies input and merges output.

#![forbid(unsafe_code)]

pub mod aabb;
pub mod mat;
pub mod predicates;
pub mod quat;
pub mod tol;
pub mod transform;
pub mod vec;

pub use aabb::Aabb;
pub use mat::{Mat3, Mat4};
pub use predicates::{
    PredicateResult, Sign, incircle, incircle_detailed, insphere, insphere_detailed, orient2d,
    orient2d_detailed, orient3d, orient3d_detailed,
};
pub use quat::Quat;
pub use tol::{
    Classification, TOL_ANG, TOL_LEN, TOL_LEN_MAX, TOL_SAGITTA, TOL_SUPPORTED_MAX,
    TOL_SUPPORTED_MIN, Tol, approx_eq, approx_eq_rel, in_supported_range, point_line_distance,
};
pub use transform::Transform;
pub use vec::{Vec2, Vec3, Vec4};

/// The kernel version string.
#[must_use]
pub fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

#[cfg(test)]
#[path = "../tests/support/oracle.rs"]
mod oracle;
