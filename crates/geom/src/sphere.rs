//! Spheres, parameterised by azimuth `u` and latitude `v`.

use plumb_math::{Aabb, Vec2, Vec3};

use crate::surface::Surface;

/// A sphere with a parameter frame. `u` is the azimuth around `axis` in
/// `[0, 2π)`, `v` the latitude in `[-π/2, π/2]` from the `e1`/`e2` equator
/// plane; `eval` is
/// `center + r (e1 cos v cos u + e2 cos v sin u + axis sin v)`, so the
/// normal from `d1` points outward when `(e1, e2, axis)` is right-handed.
/// The frame matters: after a rigid transform the poles must follow the
/// B-rep vertices, or loop parameterisations near the old poles distort
/// badly (azimuth swings rapidly near a parameter pole).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sphere {
    pub center: Vec3,
    pub radius: f64,
    /// Equator azimuth reference (`u = 0` direction).
    pub e1: Vec3,
    /// Second equator direction (`u = π/2`).
    pub e2: Vec3,
    /// Pole direction (`v = π/2`).
    pub axis: Vec3,
}

impl Sphere {
    /// Returns `None` for a non-positive or non-finite radius. The frame
    /// defaults to the world axes (poles at ±Z).
    #[must_use]
    pub fn new(center: Vec3, radius: f64) -> Option<Self> {
        if radius.is_finite() && radius > 0.0 {
            Some(Self {
                center,
                radius,
                e1: Vec3::X,
                e2: Vec3::Y,
                axis: Vec3::Z,
            })
        } else {
            None
        }
    }

    /// Unit direction at parameters `(u, v)` in the sphere frame.
    fn direction(&self, uv: Vec2) -> Vec3 {
        let (sin_u, cos_u) = uv.x.sin_cos();
        let (sin_v, cos_v) = uv.y.sin_cos();
        self.e1 * (cos_v * cos_u) + self.e2 * (cos_v * sin_u) + self.axis * sin_v
    }

    /// azimuth/latitude of a unit direction in the sphere frame.
    fn angles(&self, direction: Vec3) -> Vec2 {
        Vec2::new(
            direction.dot(self.e2).atan2(direction.dot(self.e1)),
            direction.dot(self.axis).clamp(-1.0, 1.0).asin(),
        )
    }
}

impl Surface for Sphere {
    fn eval(&self, uv: Vec2) -> Vec3 {
        self.center + self.direction(uv) * self.radius
    }

    fn d1(&self, uv: Vec2) -> (Vec3, Vec3) {
        let (sin_u, cos_u) = uv.x.sin_cos();
        let (sin_v, cos_v) = uv.y.sin_cos();
        (
            (self.e2 * cos_u - self.e1 * sin_u) * (self.radius * cos_v),
            (self.axis * cos_v - self.e1 * (sin_v * cos_u) - self.e2 * (sin_v * sin_u))
                * self.radius,
        )
    }

    fn bounds(&self) -> Option<Aabb> {
        let extent = Vec3::splat(self.radius);
        Some(Aabb::new(self.center - extent, self.center + extent))
    }

    fn closest_point(&self, p: Vec3) -> (Vec2, f64) {
        let rel = p - self.center;
        let distance = rel.length();
        let direction = rel.normalized().unwrap_or(self.axis);
        (self.angles(direction), (distance - self.radius).abs())
    }

    fn invert(&self, p: Vec3) -> Option<Vec2> {
        (p - self.center).normalized().map(|dir| self.angles(dir))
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
    fn framed_sphere_round_trips() {
        // A rotated frame (poles along the old X axis): eval/invert must
        // stay consistent in the frame, not world axes.
        let mut framed = sphere();
        framed.e1 = Vec3::new(0.36, 0.48, 0.8).normalized().expect("unit");
        framed.axis = Vec3::Z.cross(framed.e1).normalized().expect("unit");
        framed.e2 = framed.axis.cross(framed.e1).normalized().expect("unit");
        for &(u, v) in &[(0.0, 0.0), (1.1, 0.4), (-2.2, -1.0), (2.9, 1.2)] {
            let uv = Vec2::new(u, v);
            let back = framed.invert(framed.eval(uv)).expect("on sphere");
            assert!(back.distance(uv) < 1e-12, "{uv:?} -> {back:?}");
        }
        // The pole is the frame axis tip.
        let pole = framed.eval(Vec2::new(0.7, FRAC_PI_2));
        let expected = framed.center + framed.axis * framed.radius;
        assert!(pole.distance(expected) < 1e-12);
    }

    #[test]
    fn invalid_radius_is_rejected() {
        assert!(Sphere::new(Vec3::ZERO, 0.0).is_none());
        assert!(Sphere::new(Vec3::ZERO, f64::NAN).is_none());
    }
}
