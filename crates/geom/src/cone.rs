//! Right circular cones.

use plumb_math::{Aabb, Vec2, Vec3};

use crate::surface::Surface;

/// Below this the sine of the half-angle is treated as zero when inverting.
const MIN_SIN_HALF_ANGLE: f64 = 1e-12; // numeric-const: avoid dividing by ~zero at a near-flat cone

/// A right circular cone with apex `apex`, unit `axis`, half-angle
/// `half_angle ∈ (0, π/2)` and the axis pointing into the solid.
///
/// `u` is the angle around the axis and `v ≥ 0` the slant distance from the
/// apex, so the radius at `v` is `v cos(half_angle)` and the height is
/// `v sin(half_angle)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cone {
    pub apex: Vec3,
    pub axis: Vec3,
    pub half_angle: f64,
    pub e1: Vec3,
    pub e2: Vec3,
}

impl Cone {
    /// Build from an apex, an axis direction and a half-angle in radians.
    #[must_use]
    pub fn new(apex: Vec3, axis: Vec3, half_angle: f64) -> Option<Self> {
        if !(half_angle.is_finite() && half_angle > 0.0 && half_angle < std::f64::consts::FRAC_PI_2)
        {
            return None;
        }
        let axis = axis.normalized()?;
        let (e1, e2, _) = axis.orthonormal_basis()?;
        Some(Self {
            apex,
            axis,
            half_angle,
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

impl Surface for Cone {
    fn eval(&self, uv: Vec2) -> Vec3 {
        let (sin_h, cos_h) = self.half_angle.sin_cos();
        self.apex + self.radial(uv.x) * (uv.y * cos_h) + self.axis * (uv.y * sin_h)
    }

    fn d1(&self, uv: Vec2) -> (Vec3, Vec3) {
        let (sin_u, cos_u) = uv.x.sin_cos();
        let (sin_h, cos_h) = self.half_angle.sin_cos();
        (
            (self.e2 * cos_u - self.e1 * sin_u) * (uv.y * cos_h),
            self.radial(uv.x) * cos_h + self.axis * sin_h,
        )
    }

    fn bounds(&self) -> Option<Aabb> {
        None
    }

    fn closest_point(&self, p: Vec3) -> (Vec2, f64) {
        let rel = p - self.apex;
        let height = rel.dot(self.axis);
        let radial = rel - self.axis * height;
        let rho = radial.length();
        let u = if rho == 0.0 {
            0.0
        } else {
            radial.dot(self.e2).atan2(radial.dot(self.e1))
        };
        let (sin_h, cos_h) = self.half_angle.sin_cos();
        let slant = (rho * cos_h + height * sin_h).max(0.0);
        let on_cone = Vec2::new(slant * cos_h, slant * sin_h);
        let distance = (Vec2::new(rho, height) - on_cone).length();
        (Vec2::new(u, slant), distance)
    }

    fn invert(&self, p: Vec3) -> Option<Vec2> {
        let rel = p - self.apex;
        let height = rel.dot(self.axis);
        let radial = rel - self.axis * height;
        let rho = radial.length();
        let (sin_h, cos_h) = self.half_angle.sin_cos();
        let slant = if sin_h > MIN_SIN_HALF_ANGLE {
            height / sin_h
        } else {
            rho / cos_h
        };
        let u = if rho == 0.0 {
            0.0
        } else {
            radial.dot(self.e2).atan2(radial.dot(self.e1))
        };
        Some(Vec2::new(u, slant))
    }

    fn param_metric(&self, uv: Vec2) -> f64 {
        (uv.y * self.half_angle.cos()).abs().min(1.0)
    }

    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (Some(std::f64::consts::TAU), None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use plumb_math::Vec3;
    use std::f64::consts::FRAC_PI_4;

    fn cone() -> Cone {
        Cone::new(Vec3::new(0.0, 0.0, 1.0), Vec3::Z, FRAC_PI_4).expect("valid cone")
    }

    #[test]
    fn eval_invert_round_trip() {
        let cone = cone();
        for &(u, v) in &[(0.0, 1.0), (1.2, 3.0), (-2.0, 0.5)] {
            let uv = Vec2::new(u, v);
            let back = cone.invert(cone.eval(uv)).expect("on cone");
            assert!(back.distance(uv) < 1e-12, "{uv:?} -> {back:?}");
        }
    }

    #[test]
    fn surface_satisfies_the_implicit_equation() {
        let cone = cone();
        let uv = Vec2::new(0.9, 2.0);
        let p = cone.eval(uv) - cone.apex;
        let height = p.dot(cone.axis);
        let rho = (p - cone.axis * height).length();
        // 45 degrees: radius equals height.
        assert!((rho - height).abs() < 1e-12);
    }

    #[test]
    fn closest_point_beyond_the_apex_clamps_to_it() {
        let cone = cone();
        let (uv, distance) = cone.closest_point(Vec3::new(0.0, 0.0, -5.0));
        assert!(uv.y.abs() < 1e-12);
        assert!((distance - 6.0).abs() < 1e-12);
    }

    #[test]
    fn closest_point_on_the_side_is_perpendicular() {
        let cone = cone();
        let target = cone.eval(Vec2::new(0.3, 2.0));
        let outward = cone.normal(Vec2::new(0.3, 2.0)).expect("regular");
        let probe = target + outward * 4.0;
        let (uv, distance) = cone.closest_point(probe);
        assert!((distance - 4.0).abs() < 1e-12);
        assert!((uv.y - 2.0).abs() < 1e-12);
    }

    #[test]
    fn degenerate_inputs_are_rejected() {
        assert!(Cone::new(Vec3::ZERO, Vec3::ZERO, 1.0).is_none());
        assert!(Cone::new(Vec3::ZERO, Vec3::Z, 0.0).is_none());
        assert!(Cone::new(Vec3::ZERO, Vec3::Z, std::f64::consts::FRAC_PI_2).is_none());
    }
}
