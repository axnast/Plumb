//! Ellipses: a closed planar curve with two semi-axes.

use plumb_math::{Aabb, Vec3};

use crate::curve::Curve;

/// A Newton step below this is at the resolution of `f64`.
const NEWTON_EPS: f64 = 1e-16; // numeric-const: Newton step below f64 resolution

/// An ellipse `center + a cos t * u_axis + b sin t * v_axis`, `t` in radians,
/// `u_axis` and `v_axis` orthonormal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipse {
    pub center: Vec3,
    pub u_axis: Vec3,
    pub v_axis: Vec3,
    /// Semi-axis along `u_axis`.
    pub a: f64,
    /// Semi-axis along `v_axis`.
    pub b: f64,
}

impl Ellipse {
    /// Build from a center, a normal and two positive semi-axes.
    #[must_use]
    pub fn new(center: Vec3, normal: Vec3, a: f64, b: f64) -> Option<Self> {
        if !(a.is_finite() && b.is_finite() && a > 0.0 && b > 0.0) {
            return None;
        }
        let (u_axis, v_axis, _) = normal.orthonormal_basis()?;
        Some(Self {
            center,
            u_axis,
            v_axis,
            a,
            b,
        })
    }

    #[must_use]
    pub fn normal(&self) -> Vec3 {
        self.u_axis.cross(self.v_axis)
    }
}

impl Curve for Ellipse {
    fn eval(&self, t: f64) -> Vec3 {
        self.center + self.u_axis * (self.a * t.cos()) + self.v_axis * (self.b * t.sin())
    }

    fn derivative(&self, t: f64) -> Vec3 {
        self.u_axis * (-self.a * t.sin()) + self.v_axis * (self.b * t.cos())
    }

    fn bounds(&self) -> Option<Aabb> {
        let extent = Vec3::splat(self.a.max(self.b));
        Some(Aabb::new(self.center - extent, self.center + extent))
    }

    fn closest_point(&self, p: Vec3) -> (f64, f64) {
        // Newton on g(t) = (E(t) - p) · E'(t), starting from the radial angle.
        let rel = p - self.center;
        let x = rel.dot(self.u_axis);
        let y = rel.dot(self.v_axis);
        let mut t = if x == 0.0 && y == 0.0 {
            0.0
        } else {
            y.atan2(x)
        };
        for _ in 0..32 {
            let (sin, cos) = t.sin_cos();
            // Point minus p in the plane, and its derivative.
            let ex = self.a * cos - x;
            let ey = self.b * sin - y;
            let dx = -self.a * sin;
            let dy = self.b * cos;
            let g = ex * dx + ey * dy;
            let dg = dx * dx + dy * dy + ex * (-self.a * cos) + ey * (-self.b * sin);
            if dg.abs() < f64::MIN_POSITIVE {
                break;
            }
            let step = g / dg;
            t -= step;
            if step.abs() < NEWTON_EPS {
                break;
            }
        }
        let q = self.eval(t);
        (t, q.distance(p))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Vec3;

    #[test]
    fn eval_satisfies_the_implicit_equation() {
        let ellipse = Ellipse::new(Vec3::new(2.0, -1.0, 0.5), Vec3::Z, 3.0, 1.5).expect("valid");
        for i in 0..16 {
            let t = std::f64::consts::TAU * f64::from(i) / 16.0;
            let rel = ellipse.eval(t) - ellipse.center;
            let x = rel.dot(ellipse.u_axis) / 3.0;
            let y = rel.dot(ellipse.v_axis) / 1.5;
            assert!((x * x + y * y - 1.0).abs() < 1e-14);
        }
    }

    #[test]
    fn closest_point_on_axis_endpoint_is_exact() {
        let ellipse = Ellipse::new(Vec3::ZERO, Vec3::Z, 2.0, 1.0).expect("valid");
        // The point lies on the `v` axis (semi-axis `b = 1`), four units out.
        let (t, distance) = ellipse.closest_point(Vec3::new(5.0, 0.0, 0.0));
        assert!((distance - 4.0).abs() < 1e-12);
        assert!(ellipse.eval(t).distance(Vec3::new(1.0, 0.0, 0.0)) < 1e-12);
    }

    #[test]
    fn circle_special_case_has_radial_closest_point() {
        let ellipse = Ellipse::new(Vec3::ZERO, Vec3::Z, 2.0, 2.0).expect("valid");
        let (t, distance) = ellipse.closest_point(Vec3::new(0.0, 4.0, 3.0));
        assert!(ellipse.eval(t).distance(Vec3::new(0.0, 2.0, 0.0)) < 1e-12);
        assert!((distance - 13.0_f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn degenerate_inputs_are_rejected() {
        assert!(Ellipse::new(Vec3::ZERO, Vec3::ZERO, 1.0, 1.0).is_none());
        assert!(Ellipse::new(Vec3::ZERO, Vec3::Z, 0.0, 1.0).is_none());
    }
}
