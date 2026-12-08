//! Spheres, parameterised by azimuth `u` and latitude `v`.

use plumb_math::{Aabb, Vec2, Vec3};

use crate::surface::Surface;

/// A sphere. `u` is the azimuth in `[0, 2π)`, `v` the latitude in `[-π/2, π/2]`;
/// `eval` is `center + r (cos v cos u, cos v sin u, sin v)`, so the normal from
/// `d1` points outward.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sphere {
    pub center: Vec3,
    pub radius: f64,
}

impl Sphere {
    /// Returns `None` for a non-positive or non-finite radius.
    #[must_use]
    pub fn new(center: Vec3, radius: f64) -> Option<Self> {
        if radius.is_finite() && radius > 0.0 {
            Some(Self { center, radius })
        } else {
            None
        }
    }
}

fn angles(direction: Vec3) -> Vec2 {
    Vec2::new(
        direction.y.atan2(direction.x),
        direction.z.clamp(-1.0, 1.0).asin(),
    )
}

impl Surface for Sphere {
    fn eval(&self, uv: Vec2) -> Vec3 {
        let (sin_u, cos_u) = uv.x.sin_cos();
        let (sin_v, cos_v) = uv.y.sin_cos();
        self.center + Vec3::new(cos_v * cos_u, cos_v * sin_u, sin_v) * self.radius
    }

    fn d1(&self, uv: Vec2) -> (Vec3, Vec3) {
        let (sin_u, cos_u) = uv.x.sin_cos();
        let (sin_v, cos_v) = uv.y.sin_cos();
        (
            Vec3::new(-sin_u, cos_u, 0.0) * (self.radius * cos_v),
            Vec3::new(-sin_v * cos_u, -sin_v * sin_u, cos_v) * self.radius,
        )
    }

    fn bounds(&self) -> Option<Aabb> {
        let extent = Vec3::splat(self.radius);
        Some(Aabb::new(self.center - extent, self.center + extent))
    }

    fn closest_point(&self, p: Vec3) -> (Vec2, f64) {
        let rel = p - self.center;
        let distance = rel.length();
        let direction = rel.normalized().unwrap_or(Vec3::Z);
        (angles(direction), (distance - self.radius).abs())
    }

    fn invert(&self, p: Vec3) -> Option<Vec2> {
        (p - self.center).normalized().map(angles)
    }

    fn param_metric(&self, uv: Vec2) -> f64 {
        self.radius * uv.y.cos().abs().min(1.0)
    }

    fn periods(&self) -> (Option<f64>, Option<f64>) {
        (Some(std::f64::consts::TAU), None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI};

    fn sphere() -> Sphere {
        Sphere::new(Vec3::new(1.0, -2.0, 0.5), 3.0).expect("valid sphere")
    }

    #[test]
    fn eval_invert_round_trip() {
        let sphere = sphere();
        for &(u, v) in &[(0.0, 0.0), (1.0, 0.5), (-2.0, -1.0), (PI, FRAC_PI_2)] {
            let uv = Vec2::new(u, v);
            let back = sphere.invert(sphere.eval(uv)).expect("on sphere");
            assert!(back.distance(uv) < 1e-12, "{uv:?} -> {back:?}");
        }
    }

    #[test]
    fn normal_points_outward() {
        let sphere = sphere();
        let uv = Vec2::new(0.4, -0.2);
        let n = sphere.normal(uv).expect("regular");
        let radial = (sphere.eval(uv) - sphere.center)
            .normalized()
            .expect("radial");
        assert!(n.dot(radial) > 1.0 - 1e-12);
    }

    #[test]
    fn closest_point_is_exact() {
        let sphere = sphere();
        let (_, distance) = sphere.closest_point(Vec3::new(10.0, -2.0, 0.5));
        assert!((distance - 6.0).abs() < 1e-12);
        let (_, inside) = sphere.closest_point(Vec3::new(2.0, -2.0, 0.5));
        assert!((inside - 2.0).abs() < 1e-12);
    }

    #[test]
    fn invalid_radius_is_rejected() {
        assert!(Sphere::new(Vec3::ZERO, 0.0).is_none());
        assert!(Sphere::new(Vec3::ZERO, f64::NAN).is_none());
    }
}
