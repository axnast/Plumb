//! Circles: a closed planar curve with an orthonormal in-plane frame.

use plumb_math::{Aabb, Vec3};

use crate::curve::Curve;

/// A circle `center + radius * (cos t * u_axis + sin t * v_axis)`, `t` in
/// radians, `u_axis` and `v_axis` orthonormal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Circle {
    pub center: Vec3,
    pub u_axis: Vec3,
    pub v_axis: Vec3,
    pub radius: f64,
}

impl Circle {
    /// Build from a center, a normal and a radius. Returns `None` for a
    /// degenerate normal or a non-positive radius.
    #[must_use]
    pub fn new(center: Vec3, normal: Vec3, radius: f64) -> Option<Self> {
        if !(radius.is_finite() && radius > 0.0) {
            return None;
        }
        let (u_axis, v_axis, _) = normal.orthonormal_basis()?;
        Some(Self {
            center,
            u_axis,
            v_axis,
            radius,
        })
    }

    /// The plane normal `u_axis × v_axis`.
    #[must_use]
    pub fn normal(&self) -> Vec3 {
        self.u_axis.cross(self.v_axis)
    }
}

impl Curve for Circle {
    fn eval(&self, t: f64) -> Vec3 {
        self.center + self.u_axis * (self.radius * t.cos()) + self.v_axis * (self.radius * t.sin())
    }

    fn derivative(&self, t: f64) -> Vec3 {
        self.u_axis * (-self.radius * t.sin()) + self.v_axis * (self.radius * t.cos())
    }

    fn bounds(&self) -> Option<Aabb> {
        let extent = Vec3::splat(self.radius);
        Some(Aabb::new(self.center - extent, self.center + extent))
    }

    fn closest_point(&self, p: Vec3) -> (f64, f64) {
        let rel = p - self.center;
        let x = rel.dot(self.u_axis);
        let y = rel.dot(self.v_axis);
        let t = if x == 0.0 && y == 0.0 {
            0.0
        } else {
            y.atan2(x)
        };
        let q = self.eval(t);
        (t, q.distance(p))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Vec3;

    #[test]
    fn eval_stays_on_the_circle() {
        let circle = Circle::new(Vec3::new(1.0, 2.0, 3.0), Vec3::Z, 2.5).expect("valid circle");
        for i in 0..16 {
            let t = std::f64::consts::TAU * f64::from(i) / 16.0;
            let p = circle.eval(t);
            assert!((p.distance(circle.center) - 2.5).abs() < 1e-14);
            assert!((p - circle.center).dot(circle.normal()).abs() < 1e-14);
        }
    }

    #[test]
    fn derivative_is_tangent_and_perpendicular_to_the_radius() {
        let circle = Circle::new(Vec3::ZERO, Vec3::X, 1.0).expect("valid circle");
        let t = 0.7;
        let d = circle.derivative(t);
        assert!(d.dot(circle.eval(t) - circle.center).abs() < 1e-14);
        assert!((d.length() - 1.0).abs() < 1e-14);
    }

    #[test]
    fn closest_point_is_radial() {
        let circle = Circle::new(Vec3::ZERO, Vec3::Z, 1.0).expect("valid circle");
        let (t, distance) = circle.closest_point(Vec3::new(2.0, 0.0, 5.0));
        assert!(distance - 5.0_f64.hypot(1.0) < 1e-14);
        // The closest point is the radial projection, wherever the frame puts it.
        assert!(circle.eval(t).distance(Vec3::new(1.0, 0.0, 0.0)) < 1e-14);
    }

    #[test]
    fn degenerate_inputs_are_rejected() {
        assert!(Circle::new(Vec3::ZERO, Vec3::ZERO, 1.0).is_none());
        assert!(Circle::new(Vec3::ZERO, Vec3::Z, 0.0).is_none());
        assert!(Circle::new(Vec3::ZERO, Vec3::Z, -1.0).is_none());
    }
}
