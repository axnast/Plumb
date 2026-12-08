//! Plumb math: `f64` linear algebra, transforms, and the tolerance policy.
//!
//! Phase 1 will add adaptive-precision predicates (`orient2d`, `orient3d`,
//! `incircle`, `insphere`) and the filtered layer. They will live in this
//! crate and will never take a tolerance: exact signs decide topology.

#![forbid(unsafe_code)]

pub mod aabb;
pub mod mat;
pub mod quat;
pub mod tol;
pub mod transform;
pub mod vec;

pub use aabb::Aabb;
pub use mat::{Mat3, Mat4};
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
