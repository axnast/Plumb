//! Unit quaternions for rigid rotations.

use std::ops::Mul;

use crate::mat::Mat3;
use crate::vec::Vec3;

#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Quat {
    pub w: f64,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Quat {
    pub const IDENTITY: Self = Self {
        w: 1.0,
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };

    #[must_use]
    pub const fn new(w: f64, x: f64, y: f64, z: f64) -> Self {
        Self { w, x, y, z }
    }

    #[must_use]
    pub fn from_axis_angle(axis: Vec3, angle: f64) -> Self {
        let Some(axis) = axis.normalized() else {
            return Self::IDENTITY;
        };
        let half = angle * 0.5;
        let s = half.sin();
        Self::new(half.cos(), axis.x * s, axis.y * s, axis.z * s)
    }

    #[must_use]
    pub fn from_rotation_x(angle: f64) -> Self {
        Self::from_axis_angle(Vec3::X, angle)
    }

    #[must_use]
    pub fn from_rotation_y(angle: f64) -> Self {
        Self::from_axis_angle(Vec3::Y, angle)
    }

    #[must_use]
    pub fn from_rotation_z(angle: f64) -> Self {
        Self::from_axis_angle(Vec3::Z, angle)
    }

    #[must_use]
    pub fn norm(self) -> f64 {
        (self.w * self.w + self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
    }

    #[must_use]
    pub fn normalize(self) -> Option<Self> {
        let n = self.norm();
        if n > 0.0 && n.is_finite() {
            let inv = 1.0 / n;
            Some(Self::new(
                self.w * inv,
                self.x * inv,
                self.y * inv,
                self.z * inv,
            ))
        } else {
            None
        }
    }

    #[must_use]
    pub const fn conjugate(self) -> Self {
        Self::new(self.w, -self.x, -self.y, -self.z)
    }

    /// Rotate a vector by this unit quaternion.
    #[must_use]
    pub fn rotate(self, v: Vec3) -> Vec3 {
        let u = Vec3::new(self.x, self.y, self.z);
        let t = u.cross(v) * 2.0;
        v + t * self.w + u.cross(t)
    }

    #[must_use]
    pub fn to_mat3(self) -> Mat3 {
        let (w, x, y, z) = (self.w, self.x, self.y, self.z);
        let xx = x * x;
        let yy = y * y;
        let zz = z * z;
        let xy = x * y;
        let xz = x * z;
        let yz = y * z;
        let wx = w * x;
        let wy = w * y;
        let wz = w * z;
        Mat3::from_cols(
            Vec3::new(1.0 - 2.0 * (yy + zz), 2.0 * (xy + wz), 2.0 * (xz - wy)),
            Vec3::new(2.0 * (xy - wz), 1.0 - 2.0 * (xx + zz), 2.0 * (yz + wx)),
            Vec3::new(2.0 * (xz + wy), 2.0 * (yz - wx), 1.0 - 2.0 * (xx + yy)),
        )
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.w.is_finite() && self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }
}

impl Mul for Quat {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.w * rhs.w - self.x * rhs.x - self.y * rhs.y - self.z * rhs.z,
            self.w * rhs.x + self.x * rhs.w + self.y * rhs.z - self.z * rhs.y,
            self.w * rhs.y - self.x * rhs.z + self.y * rhs.w + self.z * rhs.x,
            self.w * rhs.z + self.x * rhs.y - self.y * rhs.x + self.z * rhs.w,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-12
    }

    #[test]
    fn identity_does_not_rotate() {
        let v = Vec3::new(1.0, 2.0, 3.0);
        assert_eq!(Quat::IDENTITY.rotate(v), v);
    }

    #[test]
    fn quarter_turn_about_z() {
        let q = Quat::from_rotation_z(FRAC_PI_2);
        let r = q.rotate(Vec3::X);
        assert!(close(r.x, 0.0));
        assert!(close(r.y, 1.0));
        assert!(close(r.z, 0.0));
    }

    #[test]
    fn composition_applies_rhs_first() {
        let qx = Quat::from_rotation_x(FRAC_PI_2);
        let qy = Quat::from_rotation_y(FRAC_PI_2);
        let composed = qx * qy;
        let direct = qx.rotate(qy.rotate(Vec3::Z));
        let via_matrix = composed.rotate(Vec3::Z);
        assert!(close(direct.x, via_matrix.x));
        assert!(close(direct.y, via_matrix.y));
        assert!(close(direct.z, via_matrix.z));
    }

    #[test]
    fn matrix_matches_vector_rotation() {
        let q = Quat::from_axis_angle(Vec3::new(1.0, 2.0, -0.5), 0.7);
        let m = q.to_mat3();
        let v = Vec3::new(0.3, -1.2, 2.0);
        let a = q.rotate(v);
        let b = m.mul_vec(v);
        assert!(close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z));
    }
}
