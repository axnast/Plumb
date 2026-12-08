//! Curves. Parameterisation is documented per implementation; `t` is never
//! assumed to be normalised.

use plumb_math::{Aabb, Vec3};

/// A parametric 3D curve.
pub trait Curve {
    /// Evaluate the point at parameter `t`.
    fn eval(&self, t: f64) -> Vec3;

    /// First derivative with respect to `t`.
    fn derivative(&self, t: f64) -> Vec3;

    /// A conservative bounding box, if the curve is bounded.
    fn bounds(&self) -> Option<Aabb>;

    /// Closest point to `p`: returns `(t, distance)`.
    fn closest_point(&self, p: Vec3) -> (f64, f64);
}
