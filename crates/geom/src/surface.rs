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

    /// Periods of the parameterisation, when a parameter wraps. `(Some(2π),
    /// None)` for a surface periodic in `u`, for example a cylinder.
    ///
    /// Loops that cross a seam are unwrapped with [`unwrap_uv`] so they stay
    /// continuous in parameter space.
    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (None, None)
    }
}

/// Reduce a parameter difference to the smallest equivalent one, given the
/// surface's periods. Used to unwrap a loop at a seam by accumulating deltas:
/// unlike snapping a point to its nearest representative, this has no
/// ambiguity exactly at half a period.
#[must_use]
pub fn wrap_delta(delta: Vec2, periods: (Option<f64>, Option<f64>)) -> Vec2 {
    let reduce = |value: f64, period: Option<f64>| match period {
        Some(period) => {
            let wrapped = value.rem_euclid(period);
            if wrapped > period * 0.5 {
                wrapped - period
            } else {
                wrapped
            }
        }
        None => value,
    };
    Vec2::new(reduce(delta.x, periods.0), reduce(delta.y, periods.1))
}

/// Convenience: unit normal or zero vector.
#[must_use]
pub fn normal_or_zero<S: Surface + ?Sized>(surface: &S, uv: Vec2) -> Vec3 {
    surface.normal(uv).unwrap_or(Vec3::ZERO)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{PI, TAU};

    #[test]
    fn wrap_delta_removes_whole_periods() {
        let periods = (Some(TAU), None);
        // A small step across the seam looks like a huge negative jump raw.
        let delta = wrap_delta(Vec2::new(-TAU + 0.1, 2.0), periods);
        assert!((delta.x - 0.1).abs() < 1e-12);
        assert!((delta.y - 2.0).abs() < 1e-12);
        // Exactly half a period is resolved deterministically.
        let half = wrap_delta(Vec2::new(-PI, 0.0), periods);
        assert!((half.x - PI).abs() < 1e-12);
        // No periods: unchanged.
        let plain = Vec2::new(-7.0, 5.0);
        assert!((wrap_delta(plain, (None, None)) - plain).length() < 1e-12);
    }

    #[test]
    fn closed_surfaces_declare_their_periods() {
        use crate::cylinder::Cylinder;
        use crate::torus::Torus;
        let cylinder = Cylinder::new(Vec3::ZERO, Vec3::Z, 1.0).unwrap();
        assert_eq!(cylinder.periods(), (Some(TAU), None));
        let torus = Torus::new(Vec3::ZERO, Vec3::Z, 2.0, 0.5).unwrap();
        assert_eq!(torus.periods(), (Some(TAU), Some(TAU)));
        let plane = crate::plane::Plane::from_normal(Vec3::ZERO, Vec3::Z).unwrap();
        assert_eq!(plane.periods(), (None, None));
    }
}
