//! Infinite circular cylinders.

use plumb_math::{Aabb, Vec2, Vec3};

use crate::surface::Surface;

/// An infinite cylinder around `axis` through `origin`. `u` is the angle
/// around the axis, `v` the height along it; the normal from `d1` points away
/// from the axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cylinder {
    pub origin: Vec3,
    pub axis: Vec3,
    pub radius: f64,
    /// First radial direction, perpendicular to `axis`.
    pub e1: Vec3,
    /// Second radial direction, `axis × e1`.
    pub e2: Vec3,
}

impl Cylinder {
    /// Build from an axis point, a direction and a radius. Returns `None` for a
    /// degenerate axis or an invalid radius.
    #[must_use]
    pub fn new(origin: Vec3, axis: Vec3, radius: f64) -> Option<Self> {
        if !(radius.is_finite() && radius > 0.0) {
            return None;
        }
        let axis = axis.normalized()?;
        let (e1, e2, _) = axis.orthonormal_basis()?;
        Some(Self {
            origin,
            axis,
            radius,
            e1,
            e2,
        })
    }

    /// Radial unit direction at angle `u`.
    #[must_use]
    pub fn radial(&self, u: f64) -> Vec3 {
        let (sin, cos) = u.sin_cos();
        self.e1 * cos + self.e2 * sin
    }
}

impl Surface for Cylinder {
    fn eval(&self, uv: Vec2) -> Vec3 {
        self.origin + self.radial(uv.x) * self.radius + self.axis * uv.y
    }

    fn d1(&self, uv: Vec2) -> (Vec3, Vec3) {
        let (sin, cos) = uv.x.sin_cos();
        ((self.e2 * cos - self.e1 * sin) * self.radius, self.axis)
    }

    fn bounds(&self) -> Option<Aabb> {
        None
    }

    fn closest_point(&self, p: Vec3) -> (Vec2, f64) {
        let rel = p - self.origin;
        let height = rel.dot(self.axis);
        let radial = rel - self.axis * height;
        let rho = radial.length();
        let u = if rho == 0.0 {
            0.0
        } else {
            radial.dot(self.e2).atan2(radial.dot(self.e1))
        };
        (Vec2::new(u, height), (rho - self.radius).abs())
    }

    fn invert(&self, p: Vec3) -> Option<Vec2> {
        let rel = p - self.origin;
        let height = rel.dot(self.axis);
        let radial = rel - self.axis * height;
        let rho = radial.length();
        if rho == 0.0 {
            return Some(Vec2::new(0.0, height));
        }
        Some(Vec2::new(
            radial.dot(self.e2).atan2(radial.dot(self.e1)),
            height,
        ))
    }

    fn param_metric(&self, _uv: Vec2) -> f64 {
        self.radius.min(1.0)
    }

    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (Some(std::f64::consts::TAU), None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn cylinder() -> Cylinder {
        Cylinder::new(Vec3::new(1.0, 2.0, 3.0), Vec3::Z, 2.0).expect("valid cylinder")
    }

    #[test]
    fn eval_invert_round_trip() {
        let cylinder = cylinder();
        for &(u, v) in &[(0.0, 0.0), (1.2, -5.0), (-2.5, 8.0), (PI, 1.0)] {
            let uv = Vec2::new(u, v);
            let back = cylinder.invert(cylinder.eval(uv)).expect("on cylinder");
            assert!(back.distance(uv) < 1e-12, "{uv:?} -> {back:?}");
        }
    }

    #[test]
    fn normal_is_radial() {
        let cylinder = cylinder();
        let uv = Vec2::new(0.8, 4.0);
        let n = cylinder.normal(uv).expect("regular");
        let radial = cylinder.radial(0.8);
        assert!(n.dot(radial) > 1.0 - 1e-12);
        assert!(n.dot(cylinder.axis).abs() < 1e-12);
    }

    #[test]
    fn closest_point_measures_radial_distance() {
        let cylinder = cylinder();
        let (uv, distance) = cylinder.closest_point(Vec3::new(6.0, 2.0, 7.0));
        assert!((distance - 3.0).abs() < 1e-12);
        assert!((uv.y - 4.0).abs() < 1e-12);
    }

    #[test]
    fn degenerate_inputs_are_rejected() {
        assert!(Cylinder::new(Vec3::ZERO, Vec3::ZERO, 1.0).is_none());
        assert!(Cylinder::new(Vec3::ZERO, Vec3::Z, 0.0).is_none());
    }
}
