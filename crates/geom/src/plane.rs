//! Planes, parameterised by an orthonormal in-plane frame.

use plumb_math::{Aabb, Vec2, Vec3};

use crate::surface::Surface;

/// An infinite plane `origin + u * u_axis + v * v_axis`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plane {
    pub origin: Vec3,
    pub u_axis: Vec3,
    pub v_axis: Vec3,
}

impl Plane {
    /// Build from a point and two in-plane directions. Returns `None` when the
    /// directions are degenerate or parallel.
    #[must_use]
    pub fn new(origin: Vec3, u: Vec3, v: Vec3) -> Option<Self> {
        let u_axis = u.normalized()?;
        let normal = u_axis.cross(v).normalized()?;
        let v_axis = normal.cross(u_axis);
        Some(Self {
            origin,
            u_axis,
            v_axis,
        })
    }

    /// Build from a point and a normal, choosing a deterministic in-plane frame.
    #[must_use]
    pub fn from_normal(origin: Vec3, normal: Vec3) -> Option<Self> {
        let (u, v, _) = normal.orthonormal_basis()?;
        Self::new(origin, u, v)
    }

    #[must_use]
    pub fn normal(&self) -> Vec3 {
        self.u_axis.cross(self.v_axis)
    }

    /// Signed distance of `p` from the plane, positive on the normal side.
    #[must_use]
    pub fn signed_distance(&self, p: Vec3) -> f64 {
        (p - self.origin).dot(self.normal())
    }
}

impl Surface for Plane {
    fn eval(&self, uv: Vec2) -> Vec3 {
        self.origin + self.u_axis * uv.x + self.v_axis * uv.y
    }

    fn d1(&self, _uv: Vec2) -> (Vec3, Vec3) {
        (self.u_axis, self.v_axis)
    }

    fn normal(&self, _uv: Vec2) -> Option<Vec3> {
        Some(self.normal())
    }

    fn bounds(&self) -> Option<Aabb> {
        None
    }

    fn closest_point(&self, p: Vec3) -> (Vec2, f64) {
        let rel = p - self.origin;
        let uv = Vec2::new(rel.dot(self.u_axis), rel.dot(self.v_axis));
        let d = self.signed_distance(p).abs();
        (uv, d)
    }

    fn invert(&self, p: Vec3) -> Option<Vec2> {
        Some(self.closest_point(p).0)
    }

    fn param_metric(&self, _uv: Vec2) -> f64 {
        1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_eval_invert() {
        let plane = Plane::from_normal(Vec3::new(1.0, 2.0, 3.0), Vec3::Z).unwrap();
        let uv = Vec2::new(0.25, -0.75);
        let p = plane.eval(uv);
        let back = plane.invert(p).unwrap();
        assert!((back.x - uv.x).abs() < 1e-15);
        assert!((back.y - uv.y).abs() < 1e-15);
    }

    #[test]
    fn normal_is_unit_and_perpendicular() {
        let plane = Plane::from_normal(Vec3::ZERO, Vec3::new(1.0, 1.0, 0.0)).unwrap();
        let n = plane.normal();
        assert!((n.length() - 1.0).abs() < 1e-15);
        assert!(n.dot(plane.u_axis).abs() < 1e-15);
        assert!(n.dot(plane.v_axis).abs() < 1e-15);
    }

    #[test]
    fn signed_distance_has_sign() {
        let plane = Plane::from_normal(Vec3::ZERO, Vec3::Z).unwrap();
        assert!((plane.signed_distance(Vec3::new(1.0, 2.0, 3.0)) - 3.0).abs() < 1e-15);
        assert!((plane.signed_distance(Vec3::new(1.0, 2.0, -3.0)) + 3.0).abs() < 1e-15);
    }
}
