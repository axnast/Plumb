//! Surfaces. Parameterisation and orientation are documented per
//! implementation; the normal is always computed from `d1`.

use plumb_math::{Aabb, Vec2, Vec3};

/// A parametric 3D surface.
pub trait Surface {
    /// Evaluate the point at `(u, v)`.
    fn eval(&self, uv: Vec2) -> Vec3;

    /// Partial derivatives `(dS/du, dS/dv)`.
    fn d1(&self, uv: Vec2) -> (Vec3, Vec3);

    /// Unit normal, if the parameterisation is regular at `uv`.
    fn normal(&self, uv: Vec2) -> Option<Vec3> {
        let (du, dv) = self.d1(uv);
        du.cross(dv).normalized()
    }

    /// A conservative bounding box, if the surface patch is bounded.
    fn bounds(&self) -> Option<Aabb>;

    /// Closest point to `p`: returns `((u, v), distance)`.
    fn closest_point(&self, p: Vec3) -> (Vec2, f64);

    /// Invert a point known to lie on the surface.
    fn invert(&self, p: Vec3) -> Option<Vec2>;

    /// Smallest singular value of the parameterisation Jacobian at `uv`.
    /// Used to derive a parameter-space tolerance from the linear tolerance.
    fn param_metric(&self, uv: Vec2) -> f64;
}

/// Convenience: unit normal or zero vector.
#[must_use]
pub fn normal_or_zero<S: Surface + ?Sized>(surface: &S, uv: Vec2) -> Vec3 {
    surface.normal(uv).unwrap_or(Vec3::ZERO)
}
