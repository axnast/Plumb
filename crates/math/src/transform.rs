//! Rigid-plus-uniform-scale transforms.

use std::ops::Mul;

use crate::mat::Mat4;
use crate::quat::Quat;
use crate::vec::{Vec3, Vec4};

/// A similarity transform: uniform scale, then rotation, then translation.
///
/// Non-uniform scaling is deliberately unsupported: it does not map the
/// analytic surface set (planes, cylinders, cones, spheres, tori) onto itself.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Transform {
    pub rotation: Quat,
    pub translation: Vec3,
    pub scale: f64,
}

impl Transform {
    pub const IDENTITY: Self = Self {
        rotation: Quat::IDENTITY,
        translation: Vec3::ZERO,
        scale: 1.0,
    };

    #[must_use]
    pub fn from_parts(rotation: Quat, translation: Vec3, scale: f64) -> Self {
        Self {
            rotation: rotation.normalize().unwrap_or(Quat::IDENTITY),
            translation,
            scale,
        }
    }

    #[must_use]
    pub fn from_translation(t: Vec3) -> Self {
        Self {
            translation: t,
            ..Self::IDENTITY
        }
    }

    #[must_use]
    pub fn from_rotation(rotation: Quat) -> Self {
        Self {
            rotation: rotation.normalize().unwrap_or(Quat::IDENTITY),
            ..Self::IDENTITY
        }
    }

    #[must_use]
    pub fn from_scale(scale: f64) -> Self {
        Self {
            scale,
            ..Self::IDENTITY
        }
    }

    #[must_use]
    pub fn apply_point(self, p: Vec3) -> Vec3 {
        self.rotation.rotate(p * self.scale) + self.translation
    }

    #[must_use]
    pub fn apply_vector(self, v: Vec3) -> Vec3 {
        self.rotation.rotate(v * self.scale)
    }

    /// Inverse transform, or `None` for a degenerate (zero / non-finite) scale.
    #[must_use]
    pub fn inverse(self) -> Option<Self> {
        if self.scale == 0.0 || !self.scale.is_finite() {
            return None;
        }
        let inv_scale = 1.0 / self.scale;
        let inv_rotation = self.rotation.conjugate();
        let translation = inv_rotation.rotate(-self.translation) * inv_scale;
        Some(Self {
            rotation: inv_rotation,
            translation,
            scale: inv_scale,
        })
    }

    #[must_use]
    pub fn to_mat4(self) -> Mat4 {
        let r = self.rotation.to_mat3();
        let s = self.scale;
        Mat4::from_cols(
            Vec4::new(r.cols[0].x * s, r.cols[0].y * s, r.cols[0].z * s, 0.0),
            Vec4::new(r.cols[1].x * s, r.cols[1].y * s, r.cols[1].z * s, 0.0),
            Vec4::new(r.cols[2].x * s, r.cols[2].y * s, r.cols[2].z * s, 0.0),
            Vec4::new(
                self.translation.x,
                self.translation.y,
                self.translation.z,
                1.0,
            ),
        )
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.rotation.is_finite() && self.translation.is_finite() && self.scale.is_finite()
    }
}

impl Default for Transform {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl Mul for Transform {
    type Output = Self;

    /// `a * b` applies `b` first, then `a`.
    fn mul(self, rhs: Self) -> Self {
        Self {
            rotation: (self.rotation * rhs.rotation)
                .normalize()
                .unwrap_or(Quat::IDENTITY),
            translation: self.apply_vector(rhs.translation) + self.translation,
            scale: self.scale * rhs.scale,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-12
    }

    fn assert_vec_close(a: Vec3, b: Vec3) {
        assert!(
            close(a.x, b.x) && close(a.y, b.y) && close(a.z, b.z),
            "{a:?} != {b:?}"
        );
    }

    fn sample() -> Transform {
        Transform::from_parts(
            Quat::from_axis_angle(Vec3::new(1.0, -2.0, 0.5), 0.9),
            Vec3::new(3.0, -4.0, 5.0),
            2.0,
        )
    }

    #[test]
    fn composition_matches_sequential_application() {
        let a = Transform::from_parts(
            Quat::from_rotation_z(FRAC_PI_2),
            Vec3::new(1.0, 2.0, 3.0),
            1.5,
        );
        let b = sample();
        let p = Vec3::new(0.3, -0.7, 1.1);
        assert_vec_close((a * b).apply_point(p), a.apply_point(b.apply_point(p)));
    }

    #[test]
    fn inverse_round_trip() {
        let t = sample();
        let inv = t.inverse().unwrap();
        let p = Vec3::new(1.0, 2.0, 3.0);
        assert_vec_close(inv.apply_point(t.apply_point(p)), p);
        assert_vec_close(t.apply_point(inv.apply_point(p)), p);
    }

    #[test]
    fn matrix_matches_apply() {
        let t = sample();
        let p = Vec3::new(-1.0, 0.5, 2.0);
        assert_vec_close(t.to_mat4().transform_point(p), t.apply_point(p));
    }

    #[test]
    fn zero_scale_has_no_inverse() {
        assert!(Transform::from_scale(0.0).inverse().is_none());
    }
}
