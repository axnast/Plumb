//! Tori.

use plumb_math::{Aabb, Vec2, Vec3};

use crate::surface::Surface;

/// A torus around `axis` through `center`, with major radius `major` and tube
/// radius `minor`. `u` is the angle around the axis, `v` the angle around the
/// tube.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Torus {
    pub center: Vec3,
    pub axis: Vec3,
    pub major: f64,
    pub minor: f64,
    pub e1: Vec3,
    pub e2: Vec3,
}

impl Torus {
    /// Build from a center, an axis and two positive radii.
    #[must_use]
    pub fn new(center: Vec3, axis: Vec3, major: f64, minor: f64) -> Option<Self> {
        if !(major.is_finite() && minor.is_finite() && major > 0.0 && minor > 0.0) {
            return None;
        }
        let axis = axis.normalized()?;
        let (e1, e2, _) = axis.orthonormal_basis()?;
        Some(Self {
            center,
            axis,
            major,
            minor,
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

impl Surface for Torus {
    fn eval(&self, uv: Vec2) -> Vec3 {
        let (sin_v, cos_v) = uv.y.sin_cos();
        self.center
            + self.radial(uv.x) * (self.major + self.minor * cos_v)
            + self.axis * (self.minor * sin_v)
    }

    fn d1(&self, uv: Vec2) -> (Vec3, Vec3) {
        let (sin_u, cos_u) = uv.x.sin_cos();
        let (sin_v, cos_v) = uv.y.sin_cos();
        let tangential = self.e2 * cos_u - self.e1 * sin_u;
        (
            tangential * (self.major + self.minor * cos_v),
            self.radial(uv.x) * (-self.minor * sin_v) + self.axis * (self.minor * cos_v),
        )
    }

    fn bounds(&self) -> Option<Aabb> {
        let extent = Vec3::splat(self.major + self.minor);
        Some(Aabb::new(self.center - extent, self.center + extent))
    }

    fn closest_point(&self, p: Vec3) -> (Vec2, f64) {
        let rel = p - self.center;
        let axial = rel.dot(self.axis);
        let ring = rel - self.axis * axial;
        let rho = ring.length();
        let u = if rho == 0.0 {
            0.0
        } else {
            ring.dot(self.e2).atan2(ring.dot(self.e1))
        };
        // For a fixed u the problem reduces to a circle in the (radial, axial)
        // half-plane; its exact minimiser is atan2(axial, rho - major).
        let v = if rho == self.major && axial == 0.0 {
            0.0
        } else {
            axial.atan2(rho - self.major)
        };
        let (sin_v, cos_v) = v.sin_cos();
        let dr = rho - self.major - self.minor * cos_v;
        let da = axial - self.minor * sin_v;
        (Vec2::new(u, v), dr.hypot(da))
    }

    fn invert(&self, p: Vec3) -> Option<Vec2> {
        let rel = p - self.center;
        let axial = rel.dot(self.axis);
        let ring = rel - self.axis * axial;
        let rho = ring.length();
        let u = if rho == 0.0 {
            0.0
        } else {
            ring.dot(self.e2).atan2(ring.dot(self.e1))
        };
        Some(Vec2::new(u, axial.atan2(rho - self.major)))
    }

    fn param_metric(&self, uv: Vec2) -> f64 {
        (self.major + self.minor * uv.y.cos()).abs().min(self.minor)
    }

    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (Some(std::f64::consts::TAU), Some(std::f64::consts::TAU))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Vec3;

    fn torus() -> Torus {
        Torus::new(Vec3::new(0.0, 0.0, 1.0), Vec3::Z, 5.0, 2.0).expect("valid torus")
    }

    #[test]
    fn eval_invert_round_trip() {
        let torus = torus();
        for &(u, v) in &[(0.0, 0.0), (1.2, 0.7), (-2.0, -1.1), (3.0, 2.5)] {
            let uv = Vec2::new(u, v);
            let back = torus.invert(torus.eval(uv)).expect("on torus");
            assert!(back.distance(uv) < 1e-12, "{uv:?} -> {back:?}");
        }
    }

    #[test]
    fn closest_point_is_exact() {
        let torus = torus();
        // A point on the outer equator is 0 away.
        let on = torus.eval(Vec2::new(0.0, 0.0));
        let (_, zero) = torus.closest_point(on);
        assert!(zero < 1e-12);
        // The centre is major - minor away from the inner equator.
        let (uv, distance) = torus.closest_point(Vec3::new(0.0, 0.0, 1.0));
        assert!((distance - 3.0).abs() < 1e-12);
        assert!((uv.y.abs() - std::f64::consts::PI).abs() < 1e-12);
    }

    #[test]
    fn bounds_contain_sampled_points() {
        let torus = torus();
        let bounds = torus.bounds().expect("bounded");
        for i in 0..16 {
            for j in 0..16 {
                let uv = Vec2::new(
                    std::f64::consts::TAU * f64::from(i) / 16.0,
                    std::f64::consts::TAU * f64::from(j) / 16.0,
                );
                assert!(bounds.contains_point(torus.eval(uv)));
            }
        }
    }

    #[test]
    fn degenerate_inputs_are_rejected() {
        assert!(Torus::new(Vec3::ZERO, Vec3::Z, 0.0, 1.0).is_none());
        assert!(Torus::new(Vec3::ZERO, Vec3::Z, 1.0, -1.0).is_none());
    }
}
